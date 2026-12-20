# Bioinformatics Internship

My solutions to the EdVyro bioinformatics internship tasks. Each task lives in its own folder with its own code, tests, results and README.

## Tasks

| # | Folder | Description | Status |
|---|---|---|---|
| 1 | [DNA_Sequence_Analysis_Toolkit](DNA_Sequence_Analysis_Toolkit/) | Python tool that reads a FASTA file and reports length, GC content and the longest ORF on both strands; includes the optional `--min-orf` option and GC content plot | Done |
| 2 | task-2 | Coming soon | Not started |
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

## Tools used

Python 3, Biopython, pytest, matplotlib

## Repository layout

```
bioinformatics-internship/
├── README.md
├── DNA_Sequence_Analysis_Toolkit/
│   ├── seqtools.py
│   ├── test_seqtools.py
│   ├── test_cli.py
│   ├── requirements.txt
│   ├── README.md
│   ├── data/
│   └── results/
├── task-2/
├── task-3/
├── task-4/
└── task-5/
```

## A note on the data

The datasets used in these tasks are synthetic and fictional, supplied for training. Nothing here is real patient data or a medical claim.
