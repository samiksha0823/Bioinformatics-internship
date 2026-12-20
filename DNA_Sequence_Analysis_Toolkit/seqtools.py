"""seqtools: basic DNA sequence tools (EdVyro Bioinformatics Task 1).

Run the tests:   pytest -q
Basic report:    python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv
With options:    python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv --min-orf 300 --plot

Biopython is used only to READ the FASTA file. GC content, reverse complement,
translation and the ORF search are written by hand.
"""
import argparse
import csv
import os
from itertools import product

from Bio import SeqIO

STOPS = {"TAA", "TAG", "TGA"}
START = "ATG"

# Standard genetic code, built from the compact table.
# Bases in order T, C, A, G for the 1st, 2nd and 3rd positions.
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {"".join(c): aa for c, aa in zip(product("TCAG", repeat=3), AMINO)}

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_fasta(path):
    """Return a list of (id, sequence) with sequences in upper case."""
    return [(rec.id, str(rec.seq).upper()) for rec in SeqIO.parse(path, "fasta")]


def gc_content(seq):
    """Percentage of G and C (0 to 100). Ignore case. Empty sequence -> 0.0."""
    if not seq:
        return 0.0
    seq = seq.upper()
    return 100.0 * (seq.count("G") + seq.count("C")) / len(seq)


def reverse_complement(seq):
    """ATGC -> GCAT."""
    return seq.upper().translate(COMPLEMENT)[::-1]


def translate(seq, to_stop=False):
    """Translate from the first base, codon by codon. '*' marks a stop.
    Ignore an incomplete codon at the end. If to_stop is True, stop before the first stop codon."""
    seq = seq.upper()
    protein = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa = CODON_TABLE.get(seq[i:i + 3], "X")  # X = unknown (e.g. N in the codon)
        if aa == "*" and to_stop:
            break
        protein.append(aa)
    return "".join(protein)


def _orfs_on_strand(seq):
    """Yield (start0, end0_exclusive) for every ATG...stop ORF on ONE strand (0-based).
    The stop codon is included. ORFs with no in-frame stop are ignored."""
    for frame in range(3):
        i = frame
        while i + 3 <= len(seq):
            if seq[i:i + 3] == START:
                j = i + 3
                while j + 3 <= len(seq) and seq[j:j + 3] not in STOPS:
                    j += 3
                if j + 3 <= len(seq):          # found an in-frame stop
                    yield i, j + 3
                    i = j + 3                  # continue after this ORF
                    continue
                break                          # ran off the end without a stop
            i += 3


def longest_orf(seq, min_length=0):
    """Longest ORF on either strand: ATG ... first in-frame stop (stop included in the length).
    Return a dict: strand ('+' or '-'), start and end (1-based, on the FORWARD strand, start < end),
    length_nt, protein (without the stop).
    Return None if there is no ORF, or if the longest ORF is shorter than min_length (in nt)."""
    seq = seq.upper()
    L = len(seq)
    best = None
    for strand, s in (("+", seq), ("-", reverse_complement(seq))):
        for i, j in _orfs_on_strand(s):
            length = j - i
            if best is not None and length <= best["length_nt"]:
                continue                       # ties keep the first found (forward strand first)
            if strand == "+":
                start, end = i + 1, j
            else:                              # map reverse-strand [i, j) to forward coordinates
                start, end = L - j + 1, L - i
            best = {"strand": strand, "start": start, "end": end,
                    "length_nt": length, "protein": translate(s[i:j], to_stop=True)}
    if best is not None and best["length_nt"] < min_length:
        return None
    return best


def plot_gc(rows, out_path):
    """Bar chart of GC percentage for every sequence, with the mean as a dashed line."""
    import matplotlib
    matplotlib.use("Agg")                      # no display needed
    import matplotlib.pyplot as plt

    ids = [r["id"] for r in rows]
    gcs = [r["gc_percent"] for r in rows]
    mean_gc = sum(gcs) / len(gcs)

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.bar(ids, gcs, color="#4C78A8")
    ax.axhline(mean_gc, color="#E45756", linestyle="--", label=f"mean = {mean_gc:.1f}%")
    ax.set_ylabel("GC content (%)")
    ax.set_xlabel("Sequence")
    ax.set_title("GC content of each sequence")
    ax.set_ylim(0, 100)
    ax.legend()
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main(fasta_path, out_csv, min_orf=0, plot_path=None):
    rows = []
    for seq_id, seq in read_fasta(fasta_path):
        orf = longest_orf(seq, min_length=min_orf)
        rows.append({
            "id": seq_id, "length": len(seq), "gc_percent": round(gc_content(seq), 2),
            "orf_strand": orf["strand"] if orf else "", "orf_start": orf["start"] if orf else "",
            "orf_end": orf["end"] if orf else "", "orf_length_nt": orf["length_nt"] if orf else 0,
            "protein_length_aa": len(orf["protein"]) if orf else 0,
        })
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"{'id':<12}{'len':>5}{'GC%':>7}  strand  {'start':>5}{'end':>6}{'nt':>5}{'aa':>5}")
    for r in rows:
        print(f"{r['id']:<12}{r['length']:>5}{r['gc_percent']:>7}  {r['orf_strand']:^6}  "
              f"{r['orf_start']:>5}{r['orf_end']:>6}{r['orf_length_nt']:>5}{r['protein_length_aa']:>5}")
    if min_orf:
        kept = sum(1 for r in rows if r["orf_length_nt"])
        print(f"\nMinimum ORF length {min_orf} nt: {kept} of {len(rows)} sequences have a qualifying ORF.")
    if plot_path:
        plot_gc(rows, plot_path)
        print(f"GC plot saved to {plot_path}")
    return rows


def parse_args(argv=None):
    p = argparse.ArgumentParser(description="DNA sequence summary: length, GC content and longest ORF.")
    p.add_argument("fasta", help="input FASTA file")
    p.add_argument("out_csv", help="output CSV file")
    p.add_argument("--min-orf", type=int, default=0, metavar="NT",
                   help="minimum ORF length in nucleotides, stop codon included (default: 0 = no minimum)")
    p.add_argument("--plot", nargs="?", const="results/gc_content.png", default=None, metavar="PNG",
                   help="save a GC content bar chart (default file: results/gc_content.png)")
    return p.parse_args(argv)


if __name__ == "__main__":
    args = parse_args()
    main(args.fasta, args.out_csv, min_orf=args.min_orf, plot_path=args.plot)
