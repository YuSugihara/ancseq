# ancseq
#### Version 1.4.1

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/YuSugihara/ancseq/blob/main/ancseq_colab.ipynb)
[![Interactive Viewer](https://img.shields.io/badge/Interactive_Viewer-ancseq--viewer-0f766e)](https://yusugihara.github.io/ancseq-viewer/)
[![DOI](https://img.shields.io/badge/DOI-10.1371%2Fjournal.pgen.1011653-2563eb)](https://doi.org/10.1371/journal.pgen.1011653)

## Table of contents
- [What is ancseq?](#what-is-ancseq)
- [Try ancseq in Google Colab](#try-ancseq-in-google-colab)
- [Explore results interactively with ancseq-viewer](#explore-results-interactively-with-ancseq-viewer)
- [Installation](#installation)
  + [Dependencies](#dependencies)
  + [Installation using conda](#installation-using-conda)
- [Usage](#usage)
  + [Example 1 : Running ancseq for nucleotide sequence alignment](#example-1--running-ancseq-for-nucleotide-sequence-alignment)
  + [Example 2 : Running ancseq for amino acid sequence alignment](#example-2--running-ancseq-for-amino-acid-sequence-alignment)
  + [Example 3 : Running ancseq for codon sequence alignment](#example-3--running-ancseq-for-codon-sequence-alignment)
  + [Example 4 : Running ancseq specifying outgroup](#example-4--running-ancseq-specifying-outgroup)
  + [Example 5 : Running ancseq with ```--fast``` option](#example-5--running-ancseq-with---fast-option)
- [Outputs](#outputs)
- [Workflow in ancseq](#workflow-in-ancseq)
  + [IQ-TREE command 1 : Building a phylogenetic tree](#iq-tree-command-1)
  + [IQ-TREE command 2 : Reconstructing ancestral sequences](#iq-tree-command-2)
  + [IQ-TREE command 3 : Reconstructing ancestral insertions and deletions (INDELs)](#iq-tree-command-3)
- [How does ancseq calculate codon probabilities in DNA mode?](#how-does-ancseq-calculate-codon-probabilities-in-dna-mode)


## What is ancseq?

<img src="https://github.com/YuSugihara/ancseq/blob/main/images/ancseq_workflow.png" width=400>

Ancestral sequence reconstruction estimates ancestral states from a multiple sequence alignment. ancseq is a local command-line tool that uses [IQ-TREE](https://doi.org/10.1093/molbev/msaa015) to reconstruct ancestral nucleotide, amino acid, and codon sequences. It also reconstructs ancestral gap states and reports site-wise posterior probabilities.

See the detailed [ancseq workflow](#workflow-in-ancseq) below.

### Key features

* Supports nucleotide, amino acid, and codon sequence alignments.
* Automatically infers ancestral gap states from gapped input alignments.
* Supports multithreaded [IQ-TREE](https://doi.org/10.1093/molbev/msaa015) analyses.
* Uses [ModelFinder](https://doi.org/10.1038/nmeth.4285) by default and accepts user-specified substitution models.
* Reports site-wise posterior probabilities of ancestral states.

#### Citation
Sugihara Y, Kourelis J, Contreras MP, Pai H, Harant A, Selvaraj M, Toghani A, Martinez-Anaya C*, Kamoun S* (2025) [Helper NLR immune protein NRC3 evolved to evade inhibition by a cyst nematode virulence effector](https://doi.org/10.1371/journal.pgen.1011653). _PLOS Genetics_, 21:e1011653 *Corresponding authors


## Try ancseq in Google Colab

Run ancseq in your browser without installing it locally. Upload one aligned FASTA file, configure the analysis, run ancseq, and download the results.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/YuSugihara/ancseq/blob/main/ancseq_colab.ipynb)


## Explore results interactively with ancseq-viewer

Explore `ancseq` output folders or Google Colab `ancseq_results.zip` archives directly in your browser (100% client-side, no data uploaded) — inspect site-wise posterior probabilities, map mutations onto the phylogenetic tree, compare branches, explore aligned Tree + MSA, and project probabilities & mutations onto 3D `.pdb`/`.cif` structures ([repository](https://github.com/YuSugihara/ancseq-viewer)).

[![Interactive Viewer](https://img.shields.io/badge/Interactive_Viewer-ancseq--viewer-0f766e)](https://yusugihara.github.io/ancseq-viewer/)

[![ancseq-viewer interactive demo](https://raw.githubusercontent.com/YuSugihara/ancseq-viewer/main/assets/demo.gif?v=70fcf42)](https://yusugihara.github.io/ancseq-viewer/)


## Installation
### Dependencies
#### Software
- [IQ-TREE](http://www.iqtree.org) (must be on PATH)

#### Python (>=3.8) libraries
- [biopython](https://biopython.org)

### Installation using conda
You can install ancseq with the dependencies using [anaconda](https://www.anaconda.com).
```bash
git clone https://github.com/YuSugihara/ancseq.git
cd ancseq
conda env create -f ancseq.yml
conda activate ancseq
pip install .
```
Note: IQ-TREE is installed via ancseq.yml, so no separate installation is needed. After activating the environment you can verify with:
```
iqtree -h
```
If you install ancseq outside this conda environment, install IQ-TREE separately and ensure its executable is on PATH.

## Usage

```bash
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

**⚠️ We recommend specifying an outgroup to avoid misinterpretation of ancestral states. See [Example 4](#example-4--running-ancseq-specifying-outgroup).**

+ [Example 1 : Running ancseq for nucleotide sequence alignment](#example-1--running-ancseq-for-nucleotide-sequence-alignment)
+ [Example 2 : Running ancseq for amino acid sequence alignment](#example-2--running-ancseq-for-amino-acid-sequence-alignment)
+ [Example 3 : Running ancseq for codon sequence alignment](#example-3--running-ancseq-for-codon-sequence-alignment)
+ [Example 4 : Running ancseq specifying outgroup](#example-4--running-ancseq-specifying-outgroup)
+ [Example 5 : Running ancseq with --fast option](#example-5--running-ancseq-with---fast-option)


### Example 1 : Running ancseq for nucleotide sequence alignment
```
ancseq -s test_nuc.fasta \
       -m DNA \
       -o out_dir
```

`-s` : Nucleotide sequence alignment in fasta format.

`-m` : Sequence type.

`-o` : Name of the output directory. The given name should not exist.

### Example 2 : Running ancseq for amino acid sequence alignment

```bash
ancseq -s test_aa.fasta \
       -m AA \
       -o out_dir
```

`-s` : Amino acid sequence alignment in fasta format.

`-m` : Sequence type.

`-o` : Name of the output directory. The given name should not exist.

### Example 3 : Running ancseq for codon sequence alignment

⚠️ **WARNING** IQ-TREE implements codon substitution models. However, it might take too long to build a phylogenetic tree depending on the alignment you input. In that case, we recommend running ancseq in DNA mode. ancseq can calculate the probabilities of each codon in DNA mode.

```bash
ancseq -s test_codon.fasta \
       -m CODON \
       -o out_dir
```

`-s` : Codon sequence alignment in fasta format.

`-m` : Sequence type.

`-o` : Name of the output directory. The given name should not exist.

### Example 4 : Running ancseq specifying outgroup

You can reconstruct the ancestral states without specifying an outgroup. However, the ancestral states of a node may be misinterpreted when you visualize the tree. Therefore, we recommend specifying an outgroup to avoid misinterpretation. IQ-TREE converts the rooted tree to an unrooted tree by default.

```
ancseq -s test_nuc.fasta \
       -m DNA \
       --outgroup seq_id \
       -o out_dir
```

`-s` : Nucleotide sequence alignment in fasta format.

`-m` : Sequence type.

`--outgroup` : Sequence ID of outgroup.

`-o` : Name of the output directory. The given name should not exist.

### Example 5 : Running ancseq with ```--fast``` option

```bash
ancseq -s test_nuc.fasta \
       -m DNA \
       -o out_dir \
       --fast
```

`-s` : Nucleotide sequence alignment in fasta format.

`-m` : Sequence type.

`-o` : Name of the output directory. The given name should not exist.

`--fast` : Fast search to resemble FastTree (IQ-TREE -fast).

## Outputs
Inside of `OUT_DIR` is like below.
```
├── run_info.txt
├── 00_tree
│  ├── 00_iqtree.err
│  ├── 00_iqtree.out
│  ├── test_nuc.fasta
│  ├── test_nuc.fasta.bionj
│  ├── test_nuc.fasta.ckp.gz
│  ├── test_nuc.fasta.contree
│  ├── test_nuc.fasta.iqtree
│  ├── test_nuc.fasta.log
│  ├── test_nuc.fasta.mldist
│  ├── test_nuc.fasta.model.gz
│  ├── test_nuc.fasta.splits.nex
│  └── test_nuc.fasta.treefile
├── 10_asr
│  ├── 10_iqtree.err
│  ├── 10_iqtree.out
│  ├── test_nuc.fasta
│  ├── test_nuc.fasta.ckp.gz
│  ├── test_nuc.fasta.iqtree
│  ├── test_nuc.fasta.log
│  ├── test_nuc.fasta.state.gz
│  └── test_nuc.fasta.treefile
├── 20_indels
│  ├── 20_iqtree.err
│  ├── 20_iqtree.out
│  ├── test_nuc.fasta.binary
│  ├── test_nuc.fasta.binary.ckp.gz
│  ├── test_nuc.fasta.binary.iqtree
│  ├── test_nuc.fasta.binary.log
│  ├── test_nuc.fasta.binary.state.gz
│  └── test_nuc.fasta.binary.treefile
└── 30_result
   ├── ancestral_state_result.treefile
   ├── ancestral_state_result.fasta
   ├── ancestral_state_result_with_gap.fasta
   ├── ancestral_state_result.sort.tsv
   ├── ancestral_state_result.tsv.gz
   └── ancestral_state_result.codon_prob.tsv.gz
```
- `run_info.txt` in the output directory records the ancseq and IQ-TREE versions, start time (with time zone), and command.
- The phylogenetic tree reconstructed by IQ-TREE can be found in `00_tree`.
- The results of the ancestral sequence reconstruction can be found in `30_result`.
  + `ancestral_state_result.treefile`: Phylogenetic tree with the node labels.
  + `ancestral_state_result.fasta`: FASTA file of the ancestral sequences without gaps.
  + `ancestral_state_result_with_gap.fasta`: FASTA file of the ancestral sequences with gaps.
  + `ancestral_state_result.sort.tsv` : Site-wise posterior probabilities of ancestral states.

### Interactive Visualization (`ancseq-viewer`)

Explore your `OUT_DIR` folder or Google Colab `ancseq_results.zip` directly in your browser (100% client-side, no data uploaded) using **[ancseq-viewer](https://yusugihara.github.io/ancseq-viewer/)**:
- Inspect the phylogenetic tree, site-wise posterior probabilities, and dynamically tune `--min-prob` / `--min-gap-prob`.
- Map single-site mutations onto the tree, compare any ancestor–descendant pair, design AltAll sequences, view aligned Tree + MSA, and project probabilities or mutations onto 3D `.pdb`/`.cif` structures.

## Workflow in ancseq

<img src="https://github.com/YuSugihara/ancseq/blob/main/images/ancseq_workflow.png" width=400>

- [IQ-TREE command 1](#iq-tree-command-1) : Building a phylogenetic tree.
- [IQ-TREE command 2](#iq-tree-command-2) : Reconstructing ancestral sequences.
- [IQ-TREE command 3](#iq-tree-command-3) : Reconstructing insertions and deletions (INDELs).

### IQ-TREE command 1

```bash
iqtree -s ${INPUT_FASTA} \
       -st ${SEQ_TYPE} \
       -T ${NUM_THREADS} \
       -B ${NUM_BOOTSTRAP} \
       -m MFP \
       1> /OUT_DIR/00_tree/00_iqtree.out \
       2> /OUT_DIR/00_tree/00_iqtree.err
```

`-s` : Sequence alignment in fasta format.

`-st` : Sequence type.

`-T` : Number of threads.

`-B` : Replicates for ultrafast bootstrap.

`-m MFP` : Extended model selection followed by tree inference.

If you specify the ```--fast``` option in ancseq, the IQ-TREE command 1 will change as follows.

```bash
iqtree -s ${INPUT_FASTA} \
       -st ${SEQ_TYPE} \
       -T ${NUM_THREADS} \
       --alrt ${NUM_BOOTSTRAP} \
       -m MFP \
       --fast \
       1> /OUT_DIR/00_tree/00_iqtree.out \
       2> /OUT_DIR/00_tree/00_iqtree.err
```

`-s` : Sequence alignment in fasta format.

`-st` : Sequence type.

`-T` : Number of threads.

`--alrt` : Replicates for SH approximate likelihood ratio test.

`-m MFP` : Extended model selection followed by tree inference.

`--fast` : Fast search to resemble FastTree.

### IQ-TREE command 2

```bash
iqtree -asr \
       -s ${INPUT_FASTA} \
       -te /OUT_DIR/00_tree/${INPUT_FASTA}.treefile \
       -st ${SEQ_TYPE} \
       -T ${NUM_THREADS} \
       -m ${MODEL} \
       -o ${OUTGROUP} \
       -keep_empty_seq \
       1> /OUT_DIR/10_asr/10_iqtree.out \
       2> /OUT_DIR/10_asr/10_iqtree.err
```

`-asr` : Ancestral state reconstruction by empirical Bayes.

`-s` : Sequence alignment in fasta format.

`-te` : Tree file.

`-st` : Sequence type.

`-T` : Number of threads.

`-m` : Model name.

`-o` : Outgroup sequence ID (only present if `--outgroup` was specified).

`-keep_empty_seq` : Keep empty sequences in the alignment.


### IQ-TREE command 3

```bash
iqtree -asr \
       -s ${INPUT_FASTA}.binary \
       -te /OUT_DIR/00_tree/${INPUT_FASTA}.treefile \
       -st BIN \
       -T ${NUM_THREADS} \
       -blscale \
       -m JC2 \
       -o ${OUTGROUP} \
       -keep_empty_seq \
       1> /OUT_DIR/20_indels/20_iqtree.out \
       2> /OUT_DIR/20_indels/20_iqtree.err
```

`-asr` : Ancestral state reconstruction by empirical Bayes.

`-s` : Sequence alignment in fasta format.

`-te` : Tree file.

`-st BIN` : Binary sequence type.

`-T` : Number of threads.

`-blscale` : Scale branch lengths of the tree passed via `-te` by a single factor estimated from the binary alignment.

`-m JC2` : Jukes-Cantor type binary model.

`-o` : Sequence ID of the outgroup if you specify the outgroup with `--outgroup`.

`-keep_empty_seq` : Keep empty sequences in the alignment.

#### References

1. Aadland K, Pugh C, Kolaczkowski B. 2019. High-Throughput Reconstruction of Ancestral Protein Sequence, Structure, and Molecular Function. In: Sikosek T ed. Computational Methods in Protein Evolution. Methods in Molecular Biology. New York, NY: Springer, 135–170. DOI: [10.1007/978-1-4939-8736-8_8](https://doi.org/10.1007/978-1-4939-8736-8_8).

2. VanAntwerp J, Finneran P, Dolgikh B, Woldring D. 2022. Ancestral Sequence Reconstruction and Alternate Amino Acid States Guide Protein Library Design for Directed Evolution. In: Traxlmayr MW ed. Yeast Surface Display. Methods in Molecular Biology. New York, NY: Springer US, 75–86. DOI: [10.1007/978-1-0716-2285-8_4](https://doi.org/10.1007/978-1-0716-2285-8_4).


## How does ancseq calculate codon probabilities in DNA mode?

In DNA mode, ancseq approximates codon probabilities by multiplying the nucleotide posterior probabilities of the three positions (independence assumption). This is useful when the full IQ-TREE codon model would be too slow.

For codon index j (1-based), the three nucleotide alignment columns are:
```
j1 = 3*(j-1)+1
j2 = 3*(j-1)+2
j3 = 3*(j-1)+3
```

Let `p_{j1,X}`, `p_{j2,Y}`, `p_{j3,Z}` be the posterior probabilities of nucleotides X, Y, Z at those three positions.  
For any codon xyz:
```
P_j(xyz) = p_{j1,x} * p_{j2,y} * p_{j3,z}
```

Example (methionine, ATG):
```
P_j(ATG) = p_{j1,A} * p_{j2,T} * p_{j3,G}
```

This ignores positional dependence modeled in full codon substitution analyses but is fast and practical.
