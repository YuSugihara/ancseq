"""Post-processing of IQ-TREE ancestral states, INDELs, codon probabilities, and sort tables."""

from __future__ import annotations

from itertools import zip_longest
import os
import sys

from ancseq.sequence import CODON_TO_AA, NUCLEOTIDES, STOP_CODONS
from ancseq.utils import time_stamp

UNKNOWN_STATES = frozenset({"X", "N", "NNN", "???"})


def normalize_prob(value: float) -> float:
    """Normalize negative zeros or tiny negative floating-point artifacts to 0.0."""
    return 0.0 if value <= 0.0 else float(value)


def format_prob(value: float) -> str:
    """Format a posterior probability to 5 decimal places without intermediate 4-digit rounding."""
    return f"{normalize_prob(value):.5f}"


def unknown_fallback_state(mode: str) -> str:
    """Return the canonical unknown symbol for the given reconstruction mode."""
    if mode == "CODON":
        return "NNN"
    if mode == "DNA":
        return "N"
    return "X"


def resolve_top_states(sorted_items, max_report: int, min_prob: float):
    """Select up to max_report states (always keeping top-1, filtering others by >= min_prob) and pad."""
    states_out = []
    probs_out = []
    for idx, (state_label, prob) in enumerate(sorted_items[:max_report]):
        norm_p = normalize_prob(prob)
        if idx == 0 or norm_p >= min_prob:
            states_out.append(state_label)
            probs_out.append(format_prob(norm_p))
        else:
            break
    pad = max_report - len(states_out)
    if pad > 0:
        states_out.extend([""] * pad)
        probs_out.extend([""] * pad)
    return states_out, probs_out


def merge_state_files(
    state_path_10: str,
    state_path_20: str,
    out_dir_30: str,
    mode: str,
    min_gap_prob: float,
    unobserved_sites=None,
    all_missing_sites=None,
) -> set[str]:
    """Merge IQ-TREE character state probabilities and binary gap probabilities into 30_result/.

    Returns the set of internal node IDs observed in the merged output.
    """
    gap = "---" if mode == "CODON" else "-"
    unknown_tok = unknown_fallback_state(mode)
    unobserved = set(unobserved_sites or ())
    all_missing = set(all_missing_sites or ())
    unknown_count = 0
    seen_nodes: set[str] = set()

    with open(state_path_10, encoding="utf-8") as probs_result_10, open(
        state_path_20, encoding="utf-8"
    ) as probs_result_20, open(
        os.path.join(out_dir_30, "ancestral_state_result.tsv"),
        "w",
        encoding="utf-8",
    ) as merged, open(
        os.path.join(out_dir_30, "ancestral_state_result_with_gap.fasta"),
        "w",
        encoding="utf-8",
    ) as fasta_with_gap, open(
        os.path.join(out_dir_30, "ancestral_state_result.fasta"),
        "w",
        encoding="utf-8",
    ) as fasta:
        previous_node = None
        seq_parts = []
        state_labels = None
        iter_10 = (l for l in probs_result_10 if l.strip() and not l.startswith("#"))
        iter_20 = (l for l in probs_result_20 if l.strip() and not l.startswith("#"))

        for line_10, line_20 in zip_longest(iter_10, iter_20):
            if line_10 is None or line_20 is None:
                raise ValueError(
                    f"{state_path_10} and {state_path_20} did not match in line count."
                )

            line_10 = line_10.rstrip("\n")
            line_20 = line_20.rstrip("\n")
            cols_10 = line_10.split("\t")
            cols_20 = line_20.split("\t")

            if line_10.startswith("Node\tSite"):
                if not line_20.startswith("Node\tSite"):
                    raise ValueError(
                        f"{state_path_10} and {state_path_20} header lines did not match."
                    )
                state_labels = [p.replace("p_", "") for p in cols_10[3:]]
                merged.write(f"Node\tSite\tState\t{chr(9).join(state_labels)}\t{gap}\n")
                previous_node = None
                seq_parts = []
                continue

            if state_labels is None:
                raise ValueError(f"Missing 'Node\\tSite' header in {state_path_10}.")

            node_10, node_20 = cols_10[0], cols_20[0]
            site_10, site_20 = cols_10[1], cols_20[1]
            if (node_10, site_10) != (node_20, site_20):
                raise ValueError(
                    f"{state_path_10} and {state_path_20} did not match: "
                    f"({node_10}, {site_10}) vs ({node_20}, {site_20})."
                )

            seen_nodes.add(node_10)
            state = cols_10[2]
            probs = [normalize_prob(float(p)) for p in cols_10[3:]]
            p_1 = normalize_prob(float(cols_20[4]))
            site_idx = int(site_10)

            if previous_node != node_10 and previous_node is not None:
                full_seq = "".join(seq_parts)
                fasta_with_gap.write(f">{previous_node}\n{full_seq}\n")
                fasta.write(f">{previous_node}\n{full_seq.replace('-', '')}\n")
                seq_parts = []

            formatted_probs = "\t".join(format_prob(prob) for prob in probs)
            formatted_gap = format_prob(p_1)

            # Pure missing columns (zero observed residues and zero '-' gaps) stay unknown
            # regardless of --indel-model prior or --min-gap-prob.
            if site_idx in all_missing:
                out_state = unknown_tok
                unknown_count += 1
            elif p_1 > min_gap_prob:
                out_state = gap
            elif state.strip("-?") == "":
                max_p = max(probs) if probs else 0.0
                if site_idx in unobserved or max_p <= 0.0:
                    out_state = unknown_tok
                    unknown_count += 1
                else:
                    out_state = state_labels[probs.index(max_p)]
            else:
                out_state = state

            merged.write(
                f"{node_10}\t{site_10}\t{out_state}\t{formatted_probs}\t{formatted_gap}\n"
            )
            seq_parts.append(out_state)
            previous_node = node_10

        if previous_node is not None:
            full_seq = "".join(seq_parts)
            fasta_with_gap.write(f">{previous_node}\n{full_seq}\n")
            fasta.write(f">{previous_node}\n{full_seq.replace('-', '')}\n")

    if unknown_count > 0:
        print(
            time_stamp(),
            f"Warning: {unknown_count} site/node entries had no observed characters "
            f"(all missing/stop or zero probabilities) and were written as '{unknown_tok}'.",
            file=sys.stderr,
            flush=True,
        )

    return seen_nodes


def calculate_codon_probabilities(
    merged_path: str, codon_path: str, min_gap_prob: float
) -> None:
    """Compute approximate codon posterior probabilities from site-wise DNA posteriors."""
    codon_order = [
        f"{n1}{n2}{n3}"
        for n1 in NUCLEOTIDES
        for n2 in NUCLEOTIDES
        for n3 in NUCLEOTIDES
    ]
    internal_stop_samples: list[str] = []
    internal_stop_count = 0
    mixed_gap_codons = 0

    with open(merged_path, encoding="utf-8") as merged, open(
        codon_path, "w", encoding="utf-8"
    ) as codon_prob:
        nuc_indices = None
        gap_idx = None
        current_node = None
        codon_buf = {}
        node_rows = []

        def flush_node_rows():
            nonlocal internal_stop_count
            last_coding_idx = -1
            for idx, (_n_id, _c_site, ml_codon, _row_vals) in enumerate(node_rows):
                if ml_codon not in ("---", "NNN"):
                    last_coding_idx = idx
            for idx, (n_id, c_site, ml_codon, row_vals) in enumerate(node_rows):
                if idx < last_coding_idx and ml_codon in STOP_CODONS:
                    internal_stop_count += 1
                    if len(internal_stop_samples) < 5:
                        internal_stop_samples.append(f"{n_id}:{c_site}({ml_codon})")
                codon_prob.write(
                    f"{n_id}\t{c_site}\t{ml_codon}\t{chr(9).join(row_vals)}\n"
                )
            node_rows.clear()

        for raw_line in merged:
            line = raw_line.rstrip("\n")
            if not line:
                continue
            cols = line.split("\t")
            if line.startswith("Node\tSite"):
                col_map = {name: i for i, name in enumerate(cols)}
                nuc_indices = {n: col_map[n] for n in NUCLEOTIDES}
                gap_idx = col_map["-"]
                codon_prob.write(
                    f"Node\tSite\tState\t{chr(9).join(codon_order)}\t---\n"
                )
                continue

            if nuc_indices is None:
                raise ValueError(f"Missing header in {merged_path}")

            node = cols[0]
            if current_node is not None and node != current_node:
                flush_node_rows()
                codon_buf.clear()
            current_node = node

            site = int(cols[1])
            pos_in_codon = (site - 1) % 3
            nt_state = cols[2]
            nuc_dict = {
                nuc: normalize_prob(float(cols[nuc_indices[nuc]]))
                for nuc in NUCLEOTIDES
            }
            gap_p = normalize_prob(float(cols[gap_idx]))
            codon_buf[pos_in_codon] = (nt_state, nuc_dict, gap_p)

            if pos_in_codon == 2 and len(codon_buf) == 3:
                s1, nuc_1, g1 = codon_buf[0]
                s2, nuc_2, g2 = codon_buf[1]
                s3, nuc_3, g3 = codon_buf[2]
                codon_buf.clear()

                gap_votes = sum(1 for st in (s1, s2, s3) if st == "-")
                if 0 < gap_votes < 3:
                    mixed_gap_codons += 1

                codon_probs = {
                    f"{n1}{n2}{n3}": nuc_1[n1] * nuc_2[n2] * nuc_3[n3]
                    for n1 in NUCLEOTIDES
                    for n2 in NUCLEOTIDES
                    for n3 in NUCLEOTIDES
                }
                codon_gap_prob = (g1 + g2 + g3) / 3.0
                formatted_codons = [format_prob(codon_probs[c]) for c in codon_order]
                formatted_gap = format_prob(codon_gap_prob)
                all_formatted = formatted_codons + [formatted_gap]

                if s1 == "N" and s2 == "N" and s3 == "N":
                    ml_state = "NNN"
                elif float(formatted_gap) > min_gap_prob:
                    ml_state = "---"
                else:
                    ml_state = max(codon_order, key=lambda c: codon_probs[c])
                node_rows.append((node, site // 3, ml_state, all_formatted))

        flush_node_rows()

    if mixed_gap_codons > 0:
        print(
            time_stamp(),
            f"Warning: {mixed_gap_codons} codon entry/entries had mixed gap/non-gap calls across "
            "the 3 nucleotide positions (DNA FASTA may contain non-codon-aligned gaps).",
            file=sys.stderr,
            flush=True,
        )
    if internal_stop_count > 0:
        sample_txt = ", ".join(internal_stop_samples)
        more_txt = ", ..." if internal_stop_count > len(internal_stop_samples) else ""
        print(
            time_stamp(),
            f"Warning: {internal_stop_count} internal (non-terminal) codon(s) had a stop codon "
            f"as ML state under the DNA site-independence approximation ({sample_txt}{more_txt}); "
            "inspect sort.tsv or consider running with '--mode CODON'.",
            file=sys.stderr,
            flush=True,
        )


def sort_codon_states(
    in_path: str,
    out_path: str,
    max_report: int,
    min_prob: float,
    min_gap_prob: float,
) -> None:
    """Sort candidate codons and translated amino acids descending per site into sort.tsv."""
    with open(in_path, encoding="utf-8") as ancestral_state, open(
        out_path, "w", encoding="utf-8"
    ) as ambiguous_site:
        codons = None
        for raw_line in ancestral_state:
            line = raw_line.rstrip("\n")
            if not line:
                continue
            cols = line.split("\t")
            if line.startswith("Node\tSite"):
                codons = cols[3:]
                continue

            node = cols[0]
            site = cols[1]
            called_state = cols[2]
            codon_probs = {
                codon: normalize_prob(float(prob))
                for codon, prob in zip(codons, cols[3:])
            }
            gap_p = codon_probs.get("---", 0.0)
            pad = max_report - 1

            if called_state in UNKNOWN_STATES:
                top_codons = ["NNN"] + [""] * pad
                top_codon_probs = ["0.00000"] + [""] * pad
                top_aas = ["X"] + [""] * pad
                top_aa_probs = ["0.00000"] + [""] * pad
            elif called_state == "---" or gap_p > min_gap_prob:
                top_codons = ["---"] + [""] * pad
                top_codon_probs = [format_prob(gap_p)] + [""] * pad
                top_aas = ["-"] + [""] * pad
                top_aa_probs = [format_prob(gap_p)] + [""] * pad
            else:
                non_gap = {k: v for k, v in codon_probs.items() if k != "---"}
                aa_probs = {}
                for k, v in non_gap.items():
                    aa = CODON_TO_AA[k]
                    aa_probs[aa] = aa_probs.get(aa, 0.0) + v
                codon_sorted = sorted(
                    non_gap.items(), key=lambda x: x[1], reverse=True
                )
                aa_sorted = sorted(
                    aa_probs.items(), key=lambda x: x[1], reverse=True
                )
                top_codons, top_codon_probs = resolve_top_states(
                    codon_sorted, max_report, min_prob
                )
                top_aas, top_aa_probs = resolve_top_states(
                    aa_sorted, max_report, min_prob
                )
            ambiguous_site.write(
                "{}\t{}\t{}\t{}\t{}\t{}\n".format(
                    node,
                    site,
                    "\t".join(top_codons),
                    "\t".join(top_codon_probs),
                    "\t".join(top_aas),
                    "\t".join(top_aa_probs),
                )
            )


def sort_single_states(
    in_path: str,
    out_path: str,
    max_report: int,
    min_prob: float,
    min_gap_prob: float,
) -> None:
    """Sort candidate single-character states (AA or DNA) descending per site into sort.tsv."""
    with open(in_path, encoding="utf-8") as ancestral_state, open(
        out_path, "w", encoding="utf-8"
    ) as ambiguous_site:
        state_cols = None
        for raw_line in ancestral_state:
            line = raw_line.rstrip("\n")
            if not line:
                continue
            cols = line.split("\t")
            if line.startswith("Node\tSite"):
                state_cols = cols[3:]
                continue

            node = cols[0]
            site = cols[1]
            called_state = cols[2]
            state_probs = {
                st: normalize_prob(float(prob))
                for st, prob in zip(state_cols, cols[3:])
            }
            gap_p = state_probs.get("-", 0.0)
            pad = max_report - 1

            if called_state in UNKNOWN_STATES:
                top_states = [called_state] + [""] * pad
                top_probs = ["0.00000"] + [""] * pad
            elif called_state == "-" or gap_p > min_gap_prob:
                top_states = ["-"] + [""] * pad
                top_probs = [format_prob(gap_p)] + [""] * pad
            else:
                non_gap = {k: v for k, v in state_probs.items() if k != "-"}
                state_sorted = sorted(
                    non_gap.items(), key=lambda x: x[1], reverse=True
                )
                top_states, top_probs = resolve_top_states(
                    state_sorted, max_report, min_prob
                )
            ambiguous_site.write(
                "{}\t{}\t{}\t{}\n".format(
                    node, site, "\t".join(top_states), "\t".join(top_probs)
                )
            )
