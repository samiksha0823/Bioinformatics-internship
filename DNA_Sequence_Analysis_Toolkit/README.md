# DNA Analysis Toolkit (seqtools)

## What it does
Reads a FASTA file and reports each sequence's ID, length, GC content and longest open reading frame (ORF) on both strands, then saves everything to a CSV. GC content, reverse complement, translation and the ORF search are written by hand; Biopython is used only to read the FASTA file.

**Optional upgrade (done):** a `--min-orf` command-line option for the minimum ORF length, and a `--plot` option that draws the GC content of every sequence.

## How to run
```
cd dna-analysis-toolkit
pip install -r requirements.txt
pytest -q
python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv
```

### Command-line options
| Option | Meaning |
|---|---|
| `--min-orf NT` | Minimum ORF length in nucleotides, stop codon included. Sequences with no ORF that long get an empty ORF in the CSV and `0` lengths. Default `0` (no minimum). |
| `--plot [PNG]` | Save a bar chart of GC % for every sequence, with the mean as a dashed line. Default file `results/gc_content.png`. |

Examples:
```
python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv --plot
python seqtools.py data/bio-sequences-sample.fasta results/min300.csv --min-orf 300
python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv --min-orf 150 --plot my_plot.png
```
With `--min-orf 300`, only SYN_SEQ_09 (474 nt) and SYN_SEQ_11 (345 nt) qualify.

## Results
Full table: [results/sequence_summary.csv](results/sequence_summary.csv). GC is always a **percentage (0-100)**.

| id | length | gc_percent | strand | start | end | orf_nt | protein_aa |
|---|---|---|---|---|---|---|---|
| SYN_SEQ_01 | 540 | 62.41 | + | 72 | 368 | 297 | 98 |
| SYN_SEQ_02 | 540 | 63.70 | - | 175 | 435 | 261 | 86 |
| SYN_SEQ_03 | 630 | 54.13 | - | 292 | 585 | 294 | 97 |
| SYN_SEQ_04 | 900 | 41.67 | + | 6 | 191 | 186 | 61 |
| SYN_SEQ_05 | 540 | 54.81 | + | 41 | 265 | 225 | 74 |
| SYN_SEQ_06 | 1080 | 44.17 | + | 741 | 974 | 234 | 77 |
| SYN_SEQ_07 | 810 | 63.58 | + | 145 | 390 | 246 | 81 |
| SYN_SEQ_08 | 720 | 61.11 | + | 145 | 423 | 279 | 92 |
| SYN_SEQ_09 | 900 | 63.00 | + | 424 | 897 | 474 | 157 |
| SYN_SEQ_10 | 540 | 51.11 | + | 94 | 237 | 144 | 47 |
| SYN_SEQ_11 | 360 | 40.83 | + | 3 | 347 | 345 | 114 |
| SYN_SEQ_12 | 630 | 35.24 | - | 38 | 241 | 204 | 67 |

### GC content plot
![GC content of each sequence](results/gc_content.png)

Mean GC is 53.0%. SYN_SEQ_12 is lowest (35.2%) and SYN_SEQ_02 is highest (63.7%).

## How the ORF search works
- **ORF definition:** starts at `ATG` and ends at the first in-frame stop codon (`TAA`, `TAG`, `TGA`). A candidate with no in-frame stop before the sequence ends is not counted.
- **Frames:** the search scans all 3 reading frames (starting at base 0, 1 and 2). After an ORF ends, scanning continues after its stop codon.
- **Strands:** the same search is repeated on the reverse complement, so reverse-strand ORFs are found.
- **Length:** `length_nt` **includes** the stop codon. The protein is translated **without** the stop, so `protein_length_aa = length_nt / 3 - 1`.
- **Coordinates:** 1-based, inclusive, always on the **forward** strand, with start < end. For an ORF at 0-based `[i, j)` on the reverse complement of a sequence of length `L`:
  `start = L - j + 1`, `end = L - i`.
- **Ties:** if two ORFs have equal length, the first one found is kept (forward strand before reverse).
- **Minimum length:** `--min-orf` is applied to the longest ORF, so a sequence is reported only if its longest ORF reaches the minimum.

## Checks
- **Unit tests:** `pytest -q` runs 11 tests, all passing. 6 cover the core functions (GC, reverse complement, translation, forward ORF, reverse-strand ORF, no ORF) and 5 cover the optional upgrade (minimum length, command-line arguments, CSV and plot output).
- **Independent check (Biopython):** for all 12 sequences, the reported coordinates were sliced out, reverse-complemented where needed, and translated with `Bio.Seq`. Each gave a protein starting with M, ending in a stop, with no internal stop, identical to the reported protein.
- **Brute-force check:** a separate regex-based search over both strands gave the same longest ORF length for all 12 sequences.
- **NCBI ORFfinder (manual):** *TODO before submitting: paste two sequences (e.g. SYN_SEQ_09 and SYN_SEQ_02, one per strand) into ORFfinder with minimal ORF length 75 and "ATG only" start codon, and record here that the start/end/strand match.*

## Data
Synthetic training data from EdVyro. Training only: the sequences and counts are synthetic and fictional. Do not use real patient data or make medical claims.
