"""FASTA validation, binary INDEL encoding, and genetic code tables for ancseq."""

from __future__ import annotations

import os
import re

from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import SimpleFastaParser

# Define reusable nucleotide tuple (order preserved for deterministic output).
NUCLEOTIDES = ("A", "C", "G", "T")
DNA_MISSING_CHARS = frozenset({"N", "X", "?", ".", "O", "~", "!"})
AA_MISSING_CHARS = frozenset({"X", "?", ".", "~", "!", "*"})
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})

# Characters that IQ-TREE rewrites or splits on in output Newick trees.
_IQTREE_UNSAFE_ID_RE = re.compile(r"[:(),;\[\]'\"\s+]")

# Translation of the 64 codons, computed once.
CODON_TO_AA = {
    f"{n1}{n2}{n3}": str(Seq(f"{n1}{n2}{n3}").translate())
    for n1 in NUCLEOTIDES
    for n2 in NUCLEOTIDES
    for n3 in NUCLEOTIDES
}


def sequence_to_binary(seq: str, mode: str) -> str:
    """Convert an aligned sequence into IQ-TREE binary gap (1), presence (0), or missing (-) states."""
    seq_upper = seq.upper()
    if mode == "CODON":
        if len(seq_upper) % 3 != 0:
            raise ValueError(
                f"CODON mode requires sequence length divisible by 3 (got {len(seq_upper)})."
            )
        tokens = []
        for i in range(0, len(seq_upper), 3):
            codon = seq_upper[i : i + 3]
            if codon == "---":
                tokens.append("1")
            elif (
                "-" in codon
                or codon in STOP_CODONS
                or any(ch in DNA_MISSING_CHARS for ch in codon)
            ):
                tokens.append("-")
            else:
                tokens.append("0")
        return "".join(tokens)

    if mode == "DNA":
        return "".join(
            "1" if ch == "-" else "-" if ch in DNA_MISSING_CHARS else "0"
            for ch in seq_upper
        )

    if mode == "AA":
        return "".join(
            "1" if ch == "-" else "-" if ch in AA_MISSING_CHARS else "0"
            for ch in seq_upper
        )

    raise ValueError(f"Invalid mode {mode} was given.")


def inspect_binary_columns(binary_fasta_path: str) -> tuple[set[int], set[int]]:
    """Scan a binary INDEL alignment and return (unobserved_sites, all_missing_sites).

    unobserved_sites: 1-based sites where zero sequences have an observed character ('0').
    all_missing_sites: 1-based sites where zero sequences have '0' AND zero sequences have '1'
        (every sequence has '-').
    """
    if not binary_fasta_path or not os.path.isfile(binary_fasta_path):
        return set(), set()

    has_observed = None
    has_gap = None
    with open(binary_fasta_path, encoding="utf-8") as bf:
        for _header, seq in SimpleFastaParser(bf):
            if has_observed is None:
                has_observed = [ch == "0" for ch in seq]
                has_gap = [ch == "1" for ch in seq]
            else:
                for idx, ch in enumerate(seq):
                    if idx >= len(has_observed):
                        break
                    if ch == "0":
                        has_observed[idx] = True
                    elif ch == "1":
                        has_gap[idx] = True

    if has_observed is None:
        return set(), set()

    unobserved_sites = {idx + 1 for idx, obs in enumerate(has_observed) if not obs}
    all_missing_sites = {
        idx + 1
        for idx, (obs, gp) in enumerate(zip(has_observed, has_gap))
        if not obs and not gp
    }
    return unobserved_sites, all_missing_sites


def find_unobserved_sites(binary_fasta_path: str) -> set[int]:
    """Return 1-based site indices where zero sequences have an observed character ('0')."""
    unobserved, _ = inspect_binary_columns(binary_fasta_path)
    return unobserved


def validate_alignment_fasta(fasta_path: str, mode: str, outgroup: str | None = None):
    """Validate input aligned FASTA and return (n_seqs, alignment_length, warnings)."""
    if not os.path.isfile(fasta_path):
        raise FileNotFoundError(f"Input FASTA file does not exist: {fasta_path}")

    seq_ids = []
    lengths = set()
    stop_codon_positions = set()

    with open(fasta_path, encoding="utf-8", errors="replace") as fasta_file:
        for header, seq in SimpleFastaParser(fasta_file):
            seq_id = header.split()[0] if header.strip() else ""
            if not seq_id:
                raise ValueError("Found a FASTA record with an empty header.")
            seq_ids.append(seq_id)
            lengths.add(len(seq))
            if mode == "CODON" and len(seq) % 3 == 0:
                upper_seq = seq.upper()
                for idx in range(0, len(upper_seq), 3):
                    if upper_seq[idx : idx + 3] in STOP_CODONS:
                        stop_codon_positions.add(idx // 3 + 1)

    if len(seq_ids) < 3:
        raise ValueError(
            f"At least 3 aligned sequences are required for phylogenetic ASR (found {len(seq_ids)})."
        )
    if len(seq_ids) != len(set(seq_ids)):
        seen = set()
        dups = [sid for sid in seq_ids if sid in seen or seen.add(sid)]
        raise ValueError(f"FASTA sequence IDs must be unique (duplicate: {dups[0]}).")
    if len(lengths) != 1:
        raise ValueError(
            f"All aligned sequences must have the same length (observed lengths: {sorted(lengths)})."
        )

    alignment_length = lengths.pop()
    if alignment_length == 0:
        raise ValueError("Input FASTA alignment sequences are empty (length 0).")
    if mode == "CODON" and alignment_length % 3 != 0:
        raise ValueError(
            f"CODON mode requires an alignment length divisible by 3 (got {alignment_length})."
        )

    seq_id_set = set(seq_ids)
    outgroup_ids = []
    if outgroup is not None:
        raw_parts = [og.strip() for og in outgroup.split(",")]
        if not raw_parts or any(not og for og in raw_parts):
            raise ValueError(f"Invalid --outgroup specification: '{outgroup}'.")
        missing_og = [og for og in raw_parts if og not in seq_id_set]
        if missing_og:
            raise ValueError(
                f"Specified outgroup '{missing_og[0]}' was not found in {fasta_path}."
            )
        outgroup_ids = raw_parts

    warnings = []
    colliding = [sid for sid in seq_ids if re.fullmatch(r"Node\d+", sid)]
    if colliding:
        warnings.append(
            f"Sequence ID(s) {colliding} match IQ-TREE internal node names (Node1, Node2, ...), "
            "which may cause node ambiguity."
        )
    unsafe_ids = [sid for sid in seq_ids if _IQTREE_UNSAFE_ID_RE.search(sid)]
    if unsafe_ids:
        sample = unsafe_ids[:3]
        warnings.append(
            f"Sequence ID(s) {sample} contain characters (e.g. ':', '(', ')', ',', ';', '+') "
            "that IQ-TREE may rewrite in output trees, which can break tip/outgroup name matching."
        )
    unsafe_outgroups = [og for og in outgroup_ids if _IQTREE_UNSAFE_ID_RE.search(og)]
    if unsafe_outgroups:
        warnings.append(
            f"Outgroup ID(s) {unsafe_outgroups} contain characters IQ-TREE may rewrite, "
            "which can cause IQ-TREE to reject the outgroup."
        )
    if mode == "DNA" and alignment_length % 3 != 0:
        warnings.append(
            f"DNA alignment length ({alignment_length}) is not divisible by 3; "
            "codon probability calculation will be skipped."
        )
    if mode == "CODON" and stop_codon_positions:
        sample_pos = sorted(stop_codon_positions)[:5]
        suffix = " ..." if len(stop_codon_positions) > 5 else ""
        warnings.append(
            f"Stop codon(s) detected in CODON alignment at codon site(s) {sample_pos}{suffix}; "
            "IQ-TREE treats stop codons as missing (v3.x) or rejects them (v2.x)."
        )

    return len(seq_ids), alignment_length, warnings
