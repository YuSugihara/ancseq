# ancseq
#### Version 1.4.1

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/YuSugihara/ancseq/blob/main/ancseq_colab.ipynb)
[![Interactive Viewer](https://img.shields.io/badge/Interactive_Viewer-ancseq--viewer-0f766e)](https://yusugihara.github.io/ancseq-viewer/)
[![DOI](https://img.shields.io/badge/DOI-10.1371%2Fjournal.pgen.1011653-2563eb)](https://doi.org/10.1371/journal.pgen.1011653)

**ancseq** is a command-line tool that uses [IQ-TREE](https://doi.org/10.1093/molbev/msaa015) to reconstruct ancestral nucleotide, amino acid, and codon sequences from a multiple sequence alignment, together with empirical Bayesian gap-state inference and site-wise posterior probabilities.

[Quick Start](#quick-start) · [Interactive Viewer](#interactive-viewer) · [Installation](#installation) · [Usage](#usage) · [Outputs](#outputs) · [Workflow](#workflow) · [Citation](#citation)

[![ancseq-viewer interactive demo](https://raw.githubusercontent.com/YuSugihara/ancseq-viewer/main/assets/demo.gif?v=70fcf42)](https://yusugihara.github.io/ancseq-viewer/)

## Key Features

- **DNA, amino acid, and codon ASR:** Reconstruct ancestral states across all three sequence types, or compute codon posterior probabilities directly from DNA mode (`--mode DNA`).
- **Automatic INDEL reconstruction:** Infers ancestral gap states via a binary alignment model (`JC2` in IQ-TREE) and safely handles gap-free alignments.
- **ModelFinder & multithreading:** Automatically selects the best-fit substitution model via [ModelFinder](https://doi.org/10.1038/nmeth.4285) (or uses a user-specified model) with multi-threaded IQ-TREE execution.
- **Site-wise uncertainty & AltAll support:** Exports sorted candidate posterior probabilities (`sort.tsv`) and full posterior probability tables (`tsv.gz`) for downstream robustness analyses.
- **Zero-install Colab & browser exploration:** Run in [Google Colab](https://colab.research.google.com/github/YuSugihara/ancseq/blob/main/ancseq_colab.ipynb) with a self-contained offline report (`ancseq_viewer_offline.html`), or inspect results in **[ancseq-viewer](https://yusugihara.github.io/ancseq-viewer/)**.

## Quick Start

### Option A: Run in Google Colab (No Installation)
1. Open the [ancseq Google Colab notebook](https://colab.research.google.com/github/YuSugihara/ancseq/blob/main/ancseq_colab.ipynb) (CPU runtime is sufficient).
2. Upload one aligned FASTA file and run the four cells top-to-bottom.
3. Download `ancseq_results.zip`, which automatically bundles an offline `ancseq_viewer_offline.html` report alongside all raw outputs.

### Option B: Run Locally via CLI (conda)
```bash
git clone https://github.com/YuSugihara/ancseq.git
cd ancseq
conda env create -f ancseq.yml
conda activate ancseq
pip install .

ancseq -s aligned_seqs.fasta -m AA -o out_dir --outgroup OUTGROUP_ID
```

## Interactive Viewer

Inspect `ancseq` output folders or Google Colab `ancseq_results.zip` archives directly in your browser using **[ancseq-viewer](https://yusugihara.github.io/ancseq-viewer/)** (100% client-side; no sequences or trees are ever uploaded — [repository](https://github.com/YuSugihara/ancseq-viewer)):

- Interactive phylogenetic tree with automatic bootstrap mapping, node mean posterior probability coloring, and live site-mutation mapping.
- Site-wise posterior probability plots and tables with real-time Ambiguity (`2nd PP`, default `0.20`) and Gap (`min-gap-prob`, default `0.50`) sliders.
- Branch & node comparison, live AltAll sequence design, synchronized Tree + MSA viewer, on-the-fly DNA → Codon/AA views, and 3D `.pdb`/`.cif` structure mapping.

## Installation

### Dependencies
- [IQ-TREE](http://www.iqtree.org) (must be on `PATH`; included automatically in `ancseq.yml`)
- Python >= 3.8 with [Biopython](https://biopython.org)

### Setup with Conda
```bash
git clone https://github.com/YuSugihara/ancseq.git
cd ancseq
conda env create -f ancseq.yml
conda activate ancseq
pip install .
```
Verify that IQ-TREE is available:
```bash
iqtree -h
```
If installing outside `ancseq.yml`, install IQ-TREE separately and ensure the `iqtree` executable is on your `PATH`.

## Usage

> [!TIP]
> **Specify `--outgroup` whenever possible.** IQ-TREE converts rooted trees to unrooted trees during ASR by default, which can cause ancestor–descendant polarity around the root to be misinterpreted during visualization.

Required arguments for every run: `-s` (aligned FASTA), `-m` (`DNA`, `AA`, or `CODON`), and `-o` (non-existing output directory).

### Examples
```bash
# Nucleotide sequences (also computes codon probabilities in DNA mode)
ancseq -s test_nuc.fasta -m DNA -o out_dir

# Amino acid sequences
ancseq -s test_aa.fasta -m AA -o out_dir

# Specifying an outgroup (recommended)
ancseq -s test_nuc.fasta -m DNA --outgroup seq_id -o out_dir

# Fast tree search (IQ-TREE -fast / SH-aLRT)
ancseq -s test_nuc.fasta -m DNA -o out_dir --fast

# Full codon substitution model
ancseq -s test_codon.fasta -m CODON -o out_dir
```

> [!WARNING]
> IQ-TREE codon substitution models (`-m CODON`) can be slow on large alignments. In most cases, running `--mode DNA` is much faster because `ancseq` still computes approximate codon posterior probabilities from nucleotide posteriors.

### CLI Options
```text
$ ancseq -h
usage: ancseq -s <ALIGNED_FASTA> -m <MODE> -o <OUT_DIR> [-t <INT>]

ancseq version 1.4.1

options:
  -h, --help         show this help message and exit
  -s, --seq          Sequence alignment in FASTA format.
  -m, --mode         Sequence type. [DNA/AA/CODON]
  -o, --out          Output directory. The given name must not exist.
  -t, --threads      Number of threads. [4]
  -b, --bootstrap    Replicate for bootstrap. [1000]
  --max-report       Maximum number of ambiguous sites to report at the same position. [5]
  --min-prob         Minimum probability of being reported as an ambiguous site. [0.05]
  --min-gap-prob     Minimum probability of replacing the ancestral state with a gap. [0.5]
  --fast             Use -fast option in IQ-TREE [FALSE]
  --model            Specify substitution model for IQ-TREE. IQ-TREE searches the best substitution
                     model using ModelFinder by default [MFP]
  --outgroup         Specify outgroup for IQ-TREE. [None]
  --stop-codon-prob  Stop calculation of codon probabilities in DNA mode [FALSE]
  --asr-only         Skip building tree and reconstruct ancestral states only [FALSE]
  -v, --version      show program's version number and exit
```

## Outputs

Final merged results are written to `OUT_DIR/30_result/`, alongside tree files in `00_tree/` and run provenance in `run_info.txt`. You can drop the entire `OUT_DIR` folder directly into [ancseq-viewer](https://yusugihara.github.io/ancseq-viewer/) for interactive inspection.

| File / Directory | Description |
| :--- | :--- |
| `run_info.txt` | `ancseq` & IQ-TREE versions, start timestamp (with timezone), and full CLI command |
| `00_tree/*.treefile` | Maximum-likelihood phylogenetic tree with bootstrap / SH-aLRT support values |
| `30_result/ancestral_state_result.treefile` | ASR phylogenetic tree labeled with internal node IDs (`Node1`, `Node2`, ...) |
| `30_result/ancestral_state_result.fasta` | Reconstructed ancestral sequences without gaps |
| `30_result/ancestral_state_result_with_gap.fasta` | Reconstructed ancestral sequences with inferred gaps (`p_gap > min-gap-prob`) |
| `30_result/ancestral_state_result.sort.tsv` | Top candidate states and posterior probabilities per site (sorted descending) |
| `30_result/ancestral_state_result.tsv.gz` | Complete merged site-wise posterior probabilities and gap probabilities |
| `30_result/ancestral_state_result.codon_prob.tsv.gz` | Site-wise codon probabilities in `DNA` mode (unless `--stop-codon-prob` is set) |

<details>
<summary>Full output directory structure (including intermediate <code>00_tree</code>, <code>10_asr</code>, and <code>20_indels</code> directories)</summary>

```text
OUT_DIR/
├── run_info.txt
├── 00_tree/
│   ├── 00_iqtree.err
│   ├── 00_iqtree.out
│   ├── <seq>
│   ├── <seq>.bionj
│   ├── <seq>.ckp.gz
│   ├── <seq>.contree
│   ├── <seq>.iqtree
│   ├── <seq>.log
│   ├── <seq>.mldist
│   ├── <seq>.model.gz
│   ├── <seq>.splits.nex
│   └── <seq>.treefile
├── 10_asr/
│   ├── 10_iqtree.err
│   ├── 10_iqtree.out
│   ├── <seq>
│   ├── <seq>.ckp.gz
│   ├── <seq>.iqtree
│   ├── <seq>.log
│   ├── <seq>.state.gz
│   └── <seq>.treefile
├── 20_indels/
│   ├── 20_iqtree.err
│   ├── 20_iqtree.out
│   ├── <seq>.binary
│   ├── <seq>.binary.ckp.gz
│   ├── <seq>.binary.iqtree
│   ├── <seq>.binary.log
│   ├── <seq>.binary.state.gz
│   └── <seq>.binary.treefile
└── 30_result/
    ├── ancestral_state_result.treefile
    ├── ancestral_state_result.fasta
    ├── ancestral_state_result_with_gap.fasta
    ├── ancestral_state_result.sort.tsv
    ├── ancestral_state_result.tsv.gz
    └── ancestral_state_result.codon_prob.tsv.gz
```

</details>

## Workflow

<img src="images/ancseq_workflow.png" alt="ancseq workflow diagram" width="420">

1. **Tree reconstruction (`00_tree/`)** — Runs IQ-TREE with ModelFinder (`-m MFP`) and ultrafast bootstrap (`-B`) or SH-aLRT (`--alrt --fast`). Skipped if `--asr-only` is provided.
2. **Ancestral state reconstruction (`10_asr/`)** — Reuses the selected substitution model (`-m`) and tree (`-te`) with empirical Bayes (`-asr`) and `-keep_empty_seq` (plus `-o` if `--outgroup` is set).
3. **INDEL reconstruction (`20_indels/`)** — Converts gaps into a binary `0/1` alignment and reconstructs ancestral gap probabilities with IQ-TREE (`-st BIN -blscale -m JC2`), or synthesizes `p_1 = 0` when the alignment has no gaps, then merges everything into `30_result/`.

<details>
<summary>Detailed IQ-TREE commands (Steps 1–3)</summary>

**Step 1 — Phylogenetic tree inference (default vs. `--fast`):**
```bash
# Default
iqtree -s ${INPUT_FASTA} -st ${SEQ_TYPE} -T ${NUM_THREADS} -B ${NUM_BOOTSTRAP} -m MFP \
       1> OUT_DIR/00_tree/00_iqtree.out 2> OUT_DIR/00_tree/00_iqtree.err

# With --fast (resembles FastTree using SH-aLRT)
iqtree -s ${INPUT_FASTA} -st ${SEQ_TYPE} -T ${NUM_THREADS} --alrt ${NUM_BOOTSTRAP} -m MFP --fast \
       1> OUT_DIR/00_tree/00_iqtree.out 2> OUT_DIR/00_tree/00_iqtree.err
```

**Step 2 — Ancestral state reconstruction (`-asr`):**
```bash
iqtree -asr -s ${INPUT_FASTA} -te OUT_DIR/00_tree/${SEQ_BASENAME}.treefile \
       -st ${SEQ_TYPE} -T ${NUM_THREADS} -m ${MODEL} [-o ${OUTGROUP}] -keep_empty_seq \
       1> OUT_DIR/10_asr/10_iqtree.out 2> OUT_DIR/10_asr/10_iqtree.err
```

**Step 3 — Binary INDEL reconstruction (`-st BIN -blscale -m JC2`):**
```bash
iqtree -asr -s ${INPUT_FASTA}.binary -te OUT_DIR/00_tree/${SEQ_BASENAME}.treefile \
       -st BIN -T ${NUM_THREADS} -blscale -m JC2 [-o ${OUTGROUP}] -keep_empty_seq \
       1> OUT_DIR/20_indels/20_iqtree.out 2> OUT_DIR/20_indels/20_iqtree.err
```

- `-asr`: Empirical Bayesian ancestral state reconstruction.
- `-blscale`: Scales branch lengths of `-te` by a single factor estimated from the binary gap alignment.
- `-m JC2`: Jukes-Cantor binary state model for gap (`1`) / non-gap (`0`) inference.
- `-keep_empty_seq`: Retains sequences whose columns may contain only gaps in partitions.

#### Method References
1. Aadland K, Pugh C, Kolaczkowski B. 2019. High-Throughput Reconstruction of Ancestral Protein Sequence, Structure, and Molecular Function. *Methods in Molecular Biology*, 135–170. DOI: [10.1007/978-1-4939-8736-8_8](https://doi.org/10.1007/978-1-4939-8736-8_8).
2. VanAntwerp J, Finneran P, Dolgikh B, Woldring D. 2022. Ancestral Sequence Reconstruction and Alternate Amino Acid States Guide Protein Library Design for Directed Evolution. *Methods in Molecular Biology*, 75–86. DOI: [10.1007/978-1-0716-2285-8_4](https://doi.org/10.1007/978-1-0716-2285-8_4).

</details>

### How `ancseq` calculates codon probabilities in DNA mode

In `--mode DNA`, `ancseq` approximates codon posterior probabilities from the three nucleotide positions under site independence—ideal when a full `--mode CODON` analysis is too slow.

For codon index $j$ (1-based), the corresponding nucleotide columns are $j_1 = 3(j - 1) + 1$, $j_2 = 3(j - 1) + 2$, and $j_3 = 3(j - 1) + 3$, giving:

$$P_j(xyz) = p_{j_1, x} \cdot p_{j_2, y} \cdot p_{j_3, z}$$

For example, methionine (`ATG`) at codon $j$ is computed as $P_j(\text{ATG}) = p_{j_1, A} \cdot p_{j_2, T} \cdot p_{j_3, G}$. While this ignores intra-codon positional dependence modeled by full codon substitution matrices, it is fast and practical for large alignments.

## Citation

If you use `ancseq` in your research, please cite:

Sugihara Y, Kourelis J, Contreras MP, Pai H, Harant A, Selvaraj M, Toghani A, Martínez-Anaya C\*, Kamoun S\* (2025) [Helper NLR immune protein NRC3 evolved to evade inhibition by a cyst nematode virulence effector](https://doi.org/10.1371/journal.pgen.1011653). *PLOS Genetics* 21(4): e1011653. [https://doi.org/10.1371/journal.pgen.1011653](https://doi.org/10.1371/journal.pgen.1011653) (\*Corresponding authors)

<details>
<summary>BibTeX</summary>

```bibtex
@article{sugihara2025helper,
  title   = {Helper {NLR} immune protein {NRC3} evolved to evade inhibition by a cyst nematode virulence effector},
  author  = {Sugihara, Yu and Kourelis, Jiorgos and Contreras, Mauricio P. and Pai, Hsuan and Harant, Adeline and Selvaraj, Muniyandi and Toghani, AmirAli and Mart{\'\i}nez-Anaya, Claudia and Kamoun, Sophien},
  journal = {PLOS Genetics},
  volume  = {21},
  number  = {4},
  pages   = {e1011653},
  year    = {2025},
  doi     = {10.1371/journal.pgen.1011653}
}
```

</details>
