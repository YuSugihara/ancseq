#!/usr/bin/env python3
"""Pipeline orchestrator and CLI entry point for ancseq."""

from __future__ import annotations

from datetime import datetime
import gzip
import os
import re
import shlex
import shutil
import subprocess as sbp
import sys

from Bio.SeqIO.FastaIO import SimpleFastaParser

from ancseq import __version__
from ancseq.params import Params
from ancseq.postprocess import (
    calculate_codon_probabilities,
    format_prob,
    merge_state_files,
    normalize_prob,
    resolve_top_states,
    sort_codon_states,
    sort_single_states,
)
from ancseq.sequence import (
    CODON_TO_AA,
    NUCLEOTIDES,
    find_unobserved_sites,
    inspect_binary_columns,
    sequence_to_binary,
    validate_alignment_fasta,
)
from ancseq.tree import (
    parse_newick_node_partitions,
    verify_tree_node_correspondence,
)
from ancseq.utils import call_log, clean_cmd, time_stamp

__all__ = [
    "Ancseq",
    "CODON_TO_AA",
    "NUCLEOTIDES",
    "find_iqtree_executable",
    "find_unobserved_sites",
    "format_prob",
    "inspect_binary_columns",
    "main",
    "normalize_prob",
    "parse_newick_node_partitions",
    "resolve_top_states",
    "sequence_to_binary",
    "validate_alignment_fasta",
    "verify_tree_node_correspondence",
]

_IQTREE_VER_RE = re.compile(r"IQ-TREE[^\d\n]*(\d+)\.", re.IGNORECASE)


def _get_iqtree_major_version(executable: str) -> int | None:
    """Return the major version integer of an IQ-TREE binary, or None if unreadable."""
    try:
        proc = sbp.run(
            [executable, "--version"],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
    except (OSError, sbp.SubprocessError):
        return None
    output = (proc.stdout or "") + "\n" + (proc.stderr or "")
    match = _IQTREE_VER_RE.search(output)
    return int(match.group(1)) if match else None


def find_iqtree_executable() -> str:
    """Locate an IQ-TREE v2+ binary in PATH, skipping IQ-TREE 1.x when newer versions exist."""
    seen_paths: set[str] = set()
    found_v1: str | None = None

    for name in ("iqtree", "iqtree3", "iqtree2"):
        found = shutil.which(name)
        if not found:
            continue
        real = os.path.realpath(found)
        if real in seen_paths:
            continue
        seen_paths.add(real)

        major = _get_iqtree_major_version(found)
        if major is None or major >= 2:
            return found
        if found_v1 is None:
            found_v1 = found

    if found_v1 is not None:
        raise FileNotFoundError(
            f"Found IQ-TREE 1.x at '{found_v1}', but ancseq requires IQ-TREE >= 2.0 "
            "(for -asr and -T support). Please install IQ-TREE v2 or v3."
        )
    raise FileNotFoundError(
        "Could not find 'iqtree', 'iqtree3', or 'iqtree2' in PATH. "
        "Please install IQ-TREE (>= 2.0) and ensure it is available on PATH."
    )


def _resolve_model_from_log(log_path: str) -> str | None:
    """Extract the selected substitution model from an IQ-TREE .log file."""
    if not log_path or not os.path.isfile(log_path):
        return None
    with open(log_path, encoding="utf-8", errors="replace") as log:
        for line in log:
            if line.startswith("Best-fit model:"):
                return line.split()[2]
            if line.startswith("Model of substitution:"):
                return line.split()[3]
    return None


class Ancseq:
    def __init__(self, args):
        self.args = args
        self.seq_basename = os.path.basename(self.args.seq)
        self.out_dir_00 = os.path.join(self.args.out, "00_tree")
        self.out_dir_10 = os.path.join(self.args.out, "10_asr")
        self.out_dir_20 = os.path.join(self.args.out, "20_indels")
        self.out_dir_30 = os.path.join(self.args.out, "30_result")
        self.iqtree_bin = None
        self.binary_file_name = None
        self.alignment_length = None

    def _get_iqtree_bin(self):
        if self.iqtree_bin is None:
            self.iqtree_bin = find_iqtree_executable()
        return self.iqtree_bin

    def _run_iqtree(self, cmd, out_path: str, err_path: str):
        cmd_str = clean_cmd(cmd)
        try:
            with open(out_path, "w", encoding="utf-8") as out_f, open(
                err_path, "w", encoding="utf-8"
            ) as err_f:
                sbp.run(cmd, stdout=out_f, stderr=err_f, shell=False, check=True)
        except sbp.CalledProcessError:
            call_log(err_path, cmd_str, out_path=out_path)
            sys.exit(1)

    def build_tree(self):
        print(time_stamp(), "Building tree by IQ-TREE...", flush=True)
        seq = os.path.join(self.out_dir_00, self.seq_basename)
        os.makedirs(self.out_dir_00, exist_ok=True)
        shutil.copyfile(self.args.seq, seq)
        cmd = [
            self._get_iqtree_bin(),
            "-s",
            seq,
            "-st",
            self.args.mode,
            "-T",
            str(self.args.threads),
            "-m",
            self.args.model,
        ]
        if self.args.fast:
            cmd.extend(["--fast", "--alrt", str(self.args.bootstrap)])
        else:
            cmd.extend(["-B", str(self.args.bootstrap)])
        if self.args.outgroup is not None:
            cmd.extend(["-o", self.args.outgroup])
        if self.args.seed is not None:
            cmd.extend(["-seed", str(self.args.seed)])

        self._run_iqtree(
            cmd,
            os.path.join(self.out_dir_00, "00_iqtree.out"),
            os.path.join(self.out_dir_00, "00_iqtree.err"),
        )
        print(time_stamp(), "IQ-TREE successfully finished.", flush=True)

    # Preserve legacy method name for any external caller
    built_tree = build_tree

    def check_best_model(self):
        iqtree_log = os.path.join(self.out_dir_00, f"{self.seq_basename}.log")
        best_model = _resolve_model_from_log(iqtree_log)
        if best_model:
            self.args.model = best_model
            print(
                time_stamp(),
                f"The best model in IQ-TREE was {self.args.model}.",
                flush=True,
            )
            return
        print(
            time_stamp(),
            f"Warning: 'Best-fit model:' not found in {iqtree_log}; keeping model '{self.args.model}'.",
            file=sys.stderr,
            flush=True,
        )

    def reconstruct_ancestral_state(self):
        print(time_stamp(), "Reconstructing ancestral state...", flush=True)
        seq = os.path.join(self.out_dir_10, self.seq_basename)
        tree = os.path.join(self.out_dir_00, f"{self.seq_basename}.treefile")
        os.makedirs(self.out_dir_10, exist_ok=True)
        shutil.copyfile(self.args.seq, seq)
        cmd = [
            self._get_iqtree_bin(),
            "-asr",
            "-s",
            seq,
            "-te",
            tree,
            "-st",
            self.args.mode,
            "-T",
            str(self.args.threads),
            "-m",
            self.args.model,
            "-keep_empty_seq",
        ]
        if self.args.outgroup is not None:
            cmd.extend(["-o", self.args.outgroup])
        if self.args.seed is not None:
            cmd.extend(["-seed", str(self.args.seed)])

        self._run_iqtree(
            cmd,
            os.path.join(self.out_dir_10, "10_iqtree.out"),
            os.path.join(self.out_dir_10, "10_iqtree.err"),
        )
        print(
            time_stamp(),
            "Ancestral sequence reconstruction successfully finished.",
            flush=True,
        )

    def alignment_to_binary(self):
        self.binary_file_name = os.path.join(
            self.out_dir_20, f"{self.seq_basename}.binary"
        )
        with open(self.args.seq, encoding="utf-8", errors="replace") as fasta_file, open(
            self.binary_file_name, "w", encoding="utf-8"
        ) as binary_file:
            for header, seq in SimpleFastaParser(fasta_file):
                try:
                    bin_seq = sequence_to_binary(seq, self.args.mode)
                except ValueError as exc:
                    print(time_stamp(), f"Error: {exc}", file=sys.stderr, flush=True)
                    sys.exit(1)
                binary_file.write(f">{header}\n{bin_seq}\n")

    def reconstruct_indels(self):
        print(time_stamp(), "Reconstructing INDELs...", flush=True)
        tree_10 = os.path.join(self.out_dir_10, f"{self.seq_basename}.treefile")
        tree_00 = os.path.join(self.out_dir_00, f"{self.seq_basename}.treefile")
        tree = tree_10 if os.path.isfile(tree_10) else tree_00

        os.makedirs(self.out_dir_20, exist_ok=True)
        self.alignment_to_binary()
        with open(self.binary_file_name, encoding="utf-8") as bf:
            has_gaps = any("1" in line for line in bf if not line.startswith(">"))
        if not has_gaps:
            print(
                time_stamp(),
                "No gaps observed in input alignment; skipping binary INDEL inference.",
                flush=True,
            )
            asr_state = os.path.join(self.out_dir_10, f"{self.seq_basename}.state")
            bin_state = os.path.join(
                self.out_dir_20, f"{self.seq_basename}.binary.state"
            )
            with open(asr_state, encoding="utf-8") as src, open(
                bin_state, "w", encoding="utf-8"
            ) as dst:
                dst.write("Node\tSite\tState\tp_0\tp_1\n")
                for line in src:
                    if not line or line.startswith("#") or line.startswith("Node\tSite"):
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) >= 2:
                        dst.write(f"{cols[0]}\t{cols[1]}\t0\t1.00000\t0.00000\n")
            print(time_stamp(), "INDEL reconstruction successfully finished.", flush=True)
            return

        cmd = [
            self._get_iqtree_bin(),
            "-asr",
            "-s",
            self.binary_file_name,
            "-te",
            tree,
            "-st",
            "BIN",
            "-T",
            str(self.args.threads),
            "-blscale",
            "-keep_empty_seq",
            "-m",
            self.args.indel_model,
        ]
        if self.args.outgroup is not None:
            cmd.extend(["-o", self.args.outgroup])
        if self.args.seed is not None:
            cmd.extend(["-seed", str(self.args.seed)])

        self._run_iqtree(
            cmd,
            os.path.join(self.out_dir_20, "20_iqtree.out"),
            os.path.join(self.out_dir_20, "20_iqtree.err"),
        )
        print(time_stamp(), "INDEL reconstruction successfully finished.", flush=True)

    def merge_results(self):
        os.makedirs(self.out_dir_30, exist_ok=True)
        state_path_10 = os.path.join(self.out_dir_10, f"{self.seq_basename}.state")
        state_path_20 = os.path.join(
            self.out_dir_20, f"{self.seq_basename}.binary.state"
        )
        binary_path = self.binary_file_name or os.path.join(
            self.out_dir_20, f"{self.seq_basename}.binary"
        )
        unobserved_sites, all_missing_sites = inspect_binary_columns(binary_path)

        try:
            seen_nodes = merge_state_files(
                state_path_10,
                state_path_20,
                self.out_dir_30,
                self.args.mode,
                self.args.min_gap_prob,
                unobserved_sites=unobserved_sites,
                all_missing_sites=all_missing_sites,
            )
        except ValueError as exc:
            print(time_stamp(), f"Error: {exc}", file=sys.stderr, flush=True)
            sys.exit(1)

        tree_10 = os.path.join(self.out_dir_10, f"{self.seq_basename}.treefile")
        tree_20 = os.path.join(self.out_dir_20, f"{self.seq_basename}.binary.treefile")
        if os.path.isfile(tree_10) and os.path.isfile(tree_20):
            try:
                verify_tree_node_correspondence(
                    tree_10, tree_20, expected_nodes=seen_nodes or None
                )
            except ValueError as exc:
                print(time_stamp(), f"Error: {exc}", file=sys.stderr, flush=True)
                sys.exit(1)

    def calculate_codon_prob(self):
        print(time_stamp(), "Calculating codon probabilities...", flush=True)
        merged_path = os.path.join(self.out_dir_30, "ancestral_state_result.tsv")
        codon_path = os.path.join(
            self.out_dir_30, "ancestral_state_result.codon_prob.tsv"
        )
        calculate_codon_probabilities(merged_path, codon_path, self.args.min_gap_prob)
        print(time_stamp(), "Calculation of codon probabilities finished.", flush=True)

    def sort_ambiguous_codon(self):
        print(time_stamp(), "Sorting ambiguous codons...", flush=True)
        if self.args.mode == "DNA":
            in_path = os.path.join(
                self.out_dir_30, "ancestral_state_result.codon_prob.tsv"
            )
        else:
            in_path = os.path.join(self.out_dir_30, "ancestral_state_result.tsv")
        out_path = os.path.join(self.out_dir_30, "ancestral_state_result.sort.tsv")
        sort_codon_states(
            in_path,
            out_path,
            self.args.max_report,
            self.args.min_prob,
            self.args.min_gap_prob,
        )
        print(time_stamp(), "Ambiguous codons were sorted.", flush=True)

    def sort_ambiguous_states(self):
        label = "nucleotides" if self.args.mode == "DNA" else "amino acids"
        print(time_stamp(), f"Sorting ambiguous {label}...", flush=True)
        in_path = os.path.join(self.out_dir_30, "ancestral_state_result.tsv")
        out_path = os.path.join(self.out_dir_30, "ancestral_state_result.sort.tsv")
        sort_single_states(
            in_path,
            out_path,
            self.args.max_report,
            self.args.min_prob,
            self.args.min_gap_prob,
        )
        print(time_stamp(), f"Ambiguous {label} were sorted.", flush=True)

    # Preserve legacy method name
    sort_ambiguous_aa = sort_ambiguous_states

    def copy_treefile(self):
        treefile = os.path.join(self.out_dir_10, f"{self.seq_basename}.treefile")
        shutil.copyfile(
            treefile, os.path.join(self.out_dir_30, "ancestral_state_result.treefile")
        )

    def gzip_table(self):
        merged_prefix = os.path.join(self.out_dir_30, "ancestral_state_result")
        targets = [
            os.path.join(self.out_dir_10, f"{self.seq_basename}.state"),
            os.path.join(self.out_dir_20, f"{self.seq_basename}.binary.state"),
            f"{merged_prefix}.tsv",
            f"{merged_prefix}.codon_prob.tsv",
        ]
        for path in targets:
            if os.path.isfile(path):
                with open(path, "rb") as f_in, gzip.open(
                    f"{path}.gz", "wb", compresslevel=6
                ) as f_out:
                    shutil.copyfileobj(f_in, f_out)
                os.remove(path)

    def write_run_info(self, started_at):
        out_log = os.path.join(self.out_dir_10, "10_iqtree.out")
        iqtree_version = "IQ-TREE (version unknown)"
        if os.path.isfile(out_log):
            with open(out_log, encoding="utf-8", errors="replace") as log:
                first_line = log.readline().strip()
                if first_line:
                    iqtree_version = first_line

        resolved_model = self.args.model
        if resolved_model == "MFP":
            from_10 = _resolve_model_from_log(
                os.path.join(self.out_dir_10, f"{self.seq_basename}.log")
            )
            if from_10:
                resolved_model = from_10

        extra_lines = [
            f"Model: {resolved_model}",
            f"Indel model: {self.args.indel_model}",
        ]
        if self.args.seed is not None:
            extra_lines.append(f"Seed: {self.args.seed}")
        with open(os.path.join(self.args.out, "run_info.txt"), "w", encoding="utf-8") as info:
            info.write(
                f"ancseq version {__version__}\n"
                f"{iqtree_version}\n"
                f"Started: {started_at}\n"
                f"Command: {shlex.join(sys.argv)}\n"
                + "\n".join(extra_lines)
                + "\n"
            )

    def _preflight_check(self):
        if os.path.exists(self.args.out):
            raise FileExistsError(
                f"Output directory already exists: {self.args.out}"
            )
        try:
            _, aln_len, warnings = validate_alignment_fasta(
                self.args.seq, self.args.mode, self.args.outgroup
            )
        except (FileNotFoundError, ValueError) as exc:
            print(time_stamp(), f"Error: {exc}", file=sys.stderr, flush=True)
            sys.exit(1)

        self.alignment_length = aln_len
        for warn in warnings:
            print(time_stamp(), f"Warning: {warn}", file=sys.stderr, flush=True)

        if self.args.asr_only:
            treefile = f"{self.args.seq}.treefile"
            if not os.path.isfile(treefile):
                print(
                    time_stamp(),
                    f"Error: --asr-only requires an existing treefile at '{treefile}'.",
                    file=sys.stderr,
                    flush=True,
                )
                sys.exit(1)

        cpu_count = os.cpu_count()
        if cpu_count and self.args.threads > cpu_count:
            print(
                time_stamp(),
                f"Notice: clamping --threads from {self.args.threads} to available CPU cores ({cpu_count}).",
                flush=True,
            )
            self.args.threads = cpu_count

        try:
            self._get_iqtree_bin()
        except FileNotFoundError as exc:
            print(time_stamp(), f"Error: {exc}", file=sys.stderr, flush=True)
            sys.exit(1)

    def run(self):
        started_at = datetime.now().astimezone().isoformat(timespec="seconds")
        print(time_stamp(), "Start to run ancseq.", flush=True)
        try:
            self._preflight_check()
        except FileExistsError as exc:
            print(time_stamp(), f"Error: {exc}", file=sys.stderr, flush=True)
            sys.exit(1)

        os.makedirs(self.args.out, exist_ok=False)
        if self.args.asr_only:
            print(time_stamp(), "Skipped building tree.", flush=True)
            seq = os.path.join(self.out_dir_00, self.seq_basename)
            os.makedirs(self.out_dir_00, exist_ok=True)
            shutil.copyfile(self.args.seq, seq)
            shutil.copyfile(f"{self.args.seq}.treefile", f"{seq}.treefile")
            if os.path.isfile(f"{self.args.seq}.log"):
                shutil.copyfile(f"{self.args.seq}.log", f"{seq}.log")
        else:
            self.build_tree()
        if self.args.model == "MFP" and os.path.isfile(
            os.path.join(self.out_dir_00, f"{self.seq_basename}.log")
        ):
            self.check_best_model()
        self.reconstruct_ancestral_state()
        self.reconstruct_indels()
        self.merge_results()

        can_calc_codon = (
            self.args.mode == "DNA"
            and not self.args.stop_codon_prob
            and (self.alignment_length is None or self.alignment_length % 3 == 0)
        )
        if can_calc_codon:
            self.calculate_codon_prob()
            self.sort_ambiguous_codon()
        elif self.args.mode == "CODON":
            self.sort_ambiguous_codon()
        else:
            self.sort_ambiguous_states()

        self.copy_treefile()
        self.gzip_table()
        self.write_run_info(started_at)
        print(time_stamp(), "ancseq successfully finished!", flush=True)


def main(argv=None):
    args = Params("ancseq").set_options(argv)
    Ancseq(args).run()


if __name__ == "__main__":
    main()
