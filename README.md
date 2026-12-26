# Bioinformatics Internship

My solutions to the EdVyro bioinformatics internship tasks. Each task lives in its own folder with its own code, results and README.

## Tasks

| # | Folder | Description | Status |
|---|---|---|---|
| 1 | [DNA_Sequence_Analysis_Toolkit](DNA_Sequence_Analysis_Toolkit/) | Python tool that reads a FASTA file and reports length, GC content and the longest ORF on both strands; includes the optional `--min-orf` option and GC content plot | Done |
| 2 | [Sequence_Alignment_and_Evolutionary_Tree](Sequence_Alignment_and_Evolutionary_Tree/) | Pairwise alignment of three pairs, multiple alignment of eight RVX1 sequences, conserved regions, a shared gap and a neighbour-joining tree; includes the optional BLAST of a real protein | Done |
| 3 | task-3 | Coming soon | Not started |
| 4 | task-4 | Coming soon | Not started |
| 5 | task-5 | Coming soon | Not started |

## Task 1 at a glance

**DNA Sequence Analysis Toolkit** analyses 12 synthetic DNA sequences:

- GC content, reverse complement and DNA-to-protein translation, written by hand
- Longest open reading frame (ATG to stop codon) on all 6 reading frames
- Results saved to CSV, plus a GC content bar chart
- 11 unit tests, and results cross-checked against NCBI ORFfinder

Quick start:

```
cd DNA_Sequence_Analysis_Toolkit
python -m pip install -r requirements.txt
python -m pytest -q
python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv --plot
```

See the [Task 1 README](DNA_Sequence_Analysis_Toolkit/README.md) for the full results, method and checks.

## Task 2 at a glance

**Sequence Alignment and Evolutionary Tree** compares eight related (fictional) copies of the RVX1 gene:

- Three pairs aligned with Biopython's `PairwiseAligner` using one scoring scheme: A-B is 97.33% identical, A-F 79.67% and E-H 78.17%
- Multiple alignment of all eight sequences with MUSCLE: 406 of 600 columns (67.7%) are conserved, and F, G and H share one 3-base gap at columns 121-123
- Neighbour-joining tree (with a UPGMA cross-check) showing three groups: A and B; C, D and E; F and G and H
- Optional upgrade: BLAST of human hemoglobin subunit beta (UniProt P68871), whose top five hits are the same protein in other primates
- Executed notebook, a one-command script (`run_all.py`) and a written report

Quick start:

```
cd Sequence_Alignment_and_Evolutionary_Tree
python -m pip install -r requirements.txt
cd notebooks
python -m jupyter notebook rvx1_alignment_tree.ipynb
```

See the [Task 2 README](Sequence_Alignment_and_Evolutionary_Tree/README.md) for the full results, method and checks.

## Tools used

Python 3, Biopython, matplotlib, pytest, Jupyter, MUSCLE (multiple alignment), NCBI BLAST and ORFfinder (web tools used for checks)

## Repository layout

```
bioinformatics-internship/
├── README.md
├── .gitignore
├── DNA_Sequence_Analysis_Toolkit/
│   ├── seqtools.py
│   ├── test_seqtools.py
│   ├── test_cli.py
│   ├── requirements.txt
│   ├── README.md
│   ├── data/
│   └── results/
├── Sequence_Alignment_and_Evolutionary_Tree/
│   ├── run_all.py
│   ├── requirements.txt
│   ├── README.md
│   ├── data/
│   ├── notebooks/
│   ├── results/
│   ├── blast/
│   └── report/
├── task-3/
├── task-4/
└── task-5/
```

## A note on the data

The datasets used in these tasks are synthetic and fictional, supplied for training. Nothing here is real patient data or a medical claim. The BLAST step in Task 2 uses a real, public protein from UniProt.
