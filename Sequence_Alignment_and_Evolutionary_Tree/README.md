# Sequence Alignment and Evolutionary Tree (RVX1)

EdVyro Bioinformatics Task 2. A (fictional) research group has the RVX1 gene from eight species (A to H). This project aligns three pairs of sequences, builds a multiple sequence alignment (MSA) of all eight, finds the conserved regions and the gap, and draws an evolutionary tree.

## How to run

**Option A: one command for everything (`run_all.py`).** It reads `data/homolog-sequences-sample.fasta`, runs the pairwise alignments, the multiple alignment, the conserved-region and gap analysis, and both trees, and saves everything in `results_rerun/`:
```
cd Sequence_Alignment_Evolutionary_Tree
python -m pip install -r requirements.txt
python run_all.py --aligner "C:\path\to\muscle.exe"
```
`--aligner` takes MUSCLE (v3 or v5) or Clustal Omega. If `muscle` or `clustalo` is already on your PATH, you can leave `--aligner` out. If you have no aligner program, align the sequences on the EMBL-EBI Clustal Omega website, save the aligned FASTA as `data/rvx1_aln.fasta`, and run `python run_all.py`. The script prints a full summary and saves it as `results_rerun/run_summary.txt`. Tested here with MUSCLE v3.8.1551, which gives results identical to `results/`; the MUSCLE v5 and Clustal Omega command lines follow their documentation but were not run.

**Option B: the notebook** (the same analysis with the explanations written out):
```
cd Sequence_Alignment_Evolutionary_Tree/notebooks
python -m jupyter notebook rvx1_alignment_tree.ipynb
```
Run all cells. The notebook is already executed, so the outputs can also be read on GitHub without running anything. It writes to `results/`.

## Tools and settings
| Step | Tool | Settings |
|---|---|---|
| Pairwise alignment | Biopython `PairwiseAligner` | global; match +2, mismatch -1, gap open -5, gap extend -1 (same for every pair) |
| Percent identity | own code | identical aligned positions / alignment length (gap columns count in the length, never as identical) |
| Multiple alignment | MUSCLE v3.8.1551, command line, run on 2026-12-21 | default settings: `muscle -in data/homolog-sequences-sample.fasta -out rvx1_aln_raw.fasta`; rows then put back in input order |
| Distances | Biopython `DistanceCalculator('identity')` | 1 - identical columns / alignment length |
| Tree | Biopython `DistanceTreeConstructor` | neighbour-joining (main), UPGMA (cross-check) |

The alignment in `data/rvx1_aln.fasta` can be replaced with a Clustal Omega alignment from the EMBL-EBI website (see the project pack's `msa_guide.md`); the notebook loads whatever is in that file.

## Results

### 1. Pairwise alignments
| Pair | Score | Identical / columns | Percent identity |
|---|---|---|---|
| A-B | 1152 | 584 / 600 | 97.33% |
| A-F | 830 | 478 / 600 | 79.67% |
| E-H | 803 | 469 / 600 | 78.17% |

A and B are almost the same gene, while A-F and E-H are about 78-80% identical. A-F and E-H each have two equally good alignments that differ only in where the 3-base gap sits; the table uses the first one Biopython returns (the other A-F alignment would give 481 identical positions in 601 columns, 80.03%). Full table: [results/pairwise_results.csv](results/pairwise_results.csv).

### 2. Multiple sequence alignment
- **Length:** 600 columns, 8 sequences. File: [data/rvx1_aln.fasta](data/rvx1_aln.fasta). Readable view with conservation marks: [results/rvx1_alignment_view.txt](results/rvx1_alignment_view.txt).
- **Conserved regions:** 406 of 600 columns (67.7%) are identical in all eight sequences. Conservation is spread evenly along the gene, with 35-46 fully conserved columns in every block of 60. The most conserved block is columns 421-480 (46 of 60) and the least conserved is columns 541-600 (35 of 60). The longest uninterrupted conserved stretches are columns 146-164 (19 bases), 293-309 (17) and 455-466 (12).
- **The gap:** sequences F, G and H share one 3-base gap at alignment columns 121-123. A, B, C, D and E carry `CAG` at those columns, so F, G and H have lost these three bases. The same gap in the same place in all three points to one deletion event in their common ancestor.

![Conservation along the alignment](results/conservation_plot.png)

### 3. Evolutionary tree
![Neighbour-joining tree](results/rvx1_nj_tree.png)

Files: [NJ tree (Newick)](results/rvx1_nj_tree.nwk), [UPGMA tree image](results/rvx1_upgma_tree.png), [distance matrix](results/distance_matrix.csv).

**Which sequences are most closely related?** There are three groups, and NJ and UPGMA agree on all of them:
1. **A and B** (distance 0.027, about 97% identical).
2. **C, D and E.** D and E are the closest pair (0.027) and C joins them (0.055).
3. **F, G and H.** F and G are the closest pair (0.025) and H joins them (0.070 from G, 0.078 from F).

Evidence: sequences inside a group differ at 2.5-7.8% of columns; groups 1 and 2 differ from each other at 8-9%; F, G or H differ from any of A to E at 19-22%. F, G and H also share the 3-base deletion, which none of A to E has, and 67 columns where A to E all carry one base and F, G and H all carry another. The deepest split in the tree is between (A, B, C, D, E) and (F, G, H).

**Method choice:** neighbour-joining does not assume that all lineages change at the same rate, so it is the main tree. The UPGMA tree gives the same groups, and once the NJ tree is rooted at its midpoint the two trees have exactly the same branching pattern.

**Cautions:** branch lengths are identity distances (the share of differing columns), not time. Identity distance ignores multiple changes at the same site, which matters more for the long branch to F, G and H. NJ builds an unrooted tree, so the root in the figure (midpoint) is only for display. All data are fictional.

## Optional upgrade: BLAST of a real protein
Human hemoglobin subunit beta (UniProt P68871, 147 amino acids) was searched with NCBI blastp against UniProtKB/Swiss-Prot on 2026-12-26. The top five hits are all hemoglobin subunit beta from primates (human itself, gorilla, lar gibbon, a Semnopithecus langur and Colobus polykomos), with identity falling from 100% to 95.92%. Full table and summary: [blast/BLAST_summary.md](blast/BLAST_summary.md).

## Checks
- The tree distances equal 1 - pairwise identity for A-B, A-F and E-H, so the pairwise and tree results use one identity definition (asserted in the notebook).
- NJ and UPGMA give the same three groups and the same branching pattern after midpoint rooting.
- The gap was located from the alignment itself: the same 3 columns in exactly F, G and H, and no other gaps in the alignment.

## Files
```
Sequence_Alignment_Evolutionary_Tree/
├── README.md
├── requirements.txt
├── run_all.py
├── data/
│   ├── homolog-sequences-sample.fasta
│   └── rvx1_aln.fasta
├── notebooks/
│   └── rvx1_alignment_tree.ipynb
└── results/
    ├── pairwise_results.csv
    ├── distance_matrix.csv
    ├── conservation_plot.png
    ├── rvx1_alignment_view.txt
    ├── rvx1_nj_tree.png / .nwk
    └── rvx1_upgma_tree.png / .nwk
```

## Data
Synthetic training data from EdVyro. Training only: the sequences and counts are synthetic and fictional. Do not use real patient data or make medical claims.
