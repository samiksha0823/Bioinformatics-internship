#!/usr/bin/env python3
"""Run the whole Task 2 pipeline from the supplied FASTA file.

    python run_all.py                       # uses MUSCLE / Clustal Omega if found on PATH
    python run_all.py --aligner C:\\tools\\muscle.exe
    python run_all.py --aligner C:\\tools\\clustalo.exe

Steps: 1) three pairwise alignments  2) multiple sequence alignment  3) conserved regions and gaps
       4) neighbour-joining and UPGMA trees.
If no aligner is available but data/rvx1_aln.fasta exists (for example saved from the EMBL-EBI
Clustal Omega website), that alignment is used instead.
All results go to the folder given by --out (default: results_rerun).
"""
import argparse
import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import AlignIO, Phylo, SeqIO
from Bio.Align import PairwiseAligner
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor

ROOT = Path(__file__).resolve().parent
FASTA = ROOT / "data" / "homolog-sequences-sample.fasta"
SAVED_ALN = ROOT / "data" / "rvx1_aln.fasta"
PAIRS = [("SYN_HOM_A", "SYN_HOM_B"), ("SYN_HOM_A", "SYN_HOM_F"), ("SYN_HOM_E", "SYN_HOM_H")]

summary = []


def say(text=""):
    print(text)
    summary.append(text)


# ---------------------------------------------------------------- 1. pairwise
def pairwise_step(records, out):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    results = []
    for id1, id2 in PAIRS:
        alns = aligner.align(str(records[id1].seq), str(records[id2].seq))
        best = alns[0]                                  # first of the optimal alignments
        r1, r2 = best[0], best[1]
        identical = sum(a == b for a, b in zip(r1, r2) if a != "-")
        results.append({
            "pair": f"{id1[-1]}-{id2[-1]}", "score": best.score, "optimal_alignments": len(alns),
            "identical": identical, "alignment_length": len(r1),
            "gap_columns": r1.count("-") + r2.count("-"),
            "percent_identity": round(100 * identical / len(r1), 2)})
    with open(out / "pairwise_results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)
    say("1. PAIRWISE ALIGNMENTS (match +2, mismatch -1, gap open -5, gap extend -1)")
    say(f"   {'pair':<6}{'score':>8}{'identical':>11}{'columns':>9}{'identity %':>12}{'optimal alns':>14}")
    for r in results:
        say(f"   {r['pair']:<6}{r['score']:>8}{r['identical']:>11}{r['alignment_length']:>9}"
            f"{r['percent_identity']:>12}{r['optimal_alignments']:>14}")
    return results


# ---------------------------------------------------------------- 2. MSA
def run_aligner(exe, out):
    """Run MUSCLE (v3 or v5) or Clustal Omega on the FASTA. Returns (alignment_path, tool_description)."""
    raw = out / "rvx1_aln_raw.fasta"
    name = Path(exe).stem.lower()
    if "clustal" in name:
        cmd = [exe, "-i", str(FASTA), "-o", str(raw), "--outfmt=fa", "--force"]
        tool = "Clustal Omega"
    else:
        ver = subprocess.run([exe, "-version"], capture_output=True, text=True)
        text = (ver.stdout + ver.stderr).strip().splitlines()[0] if (ver.stdout + ver.stderr).strip() else "MUSCLE"
        if re.search(r"(?i)muscle\s+v?5", text):
            cmd = [exe, "-align", str(FASTA), "-output", str(raw)]
        else:
            cmd = [exe, "-in", str(FASTA), "-out", str(raw)]
        tool = text
    subprocess.run(cmd, check=True, capture_output=True)
    return raw, f"{tool} (command: {' '.join(Path(c).name if i == 0 else c for i, c in enumerate(cmd))})"


def msa_step(records, aligner_arg, out):
    exe = aligner_arg or shutil.which("muscle") or shutil.which("clustalo")
    if exe:
        raw, tool = run_aligner(exe, out)
    elif SAVED_ALN.exists():
        raw, tool = SAVED_ALN, f"saved alignment {SAVED_ALN.name} (no aligner program found)"
    else:
        sys.exit("No aligner found and data/rvx1_aln.fasta does not exist.\n"
                 "Either install MUSCLE or Clustal Omega and pass --aligner PATH, or align the sequences on the\n"
                 "EMBL-EBI Clustal Omega website and save the 'aligned sequences' FASTA as data/rvx1_aln.fasta.")
    by_id = {r.id: r for r in SeqIO.parse(raw, "fasta")}
    ordered = [by_id[i] for i in records]               # put rows back in input order
    SeqIO.write(ordered, out / "rvx1_aln.fasta", "fasta")
    return AlignIO.read(out / "rvx1_aln.fasta", "fasta"), tool


def runs(positions):
    out = []
    for p in positions:
        if out and p == out[-1][1] + 1:
            out[-1][1] = p
        else:
            out.append([p, p])
    return [tuple(r) for r in out]


def analyse_alignment(aln, tool, out):
    L = aln.get_alignment_length()
    say()
    say(f"2. MULTIPLE SEQUENCE ALIGNMENT   tool: {tool}")
    say(f"   {len(aln)} sequences, alignment length {L}")
    conserved = [i + 1 for i in range(L) if len({r.seq[i] for r in aln}) == 1 and aln[0].seq[i] != "-"]
    say(f"   fully conserved columns: {len(conserved)} of {L} ({100 * len(conserved) / L:.1f}%)")
    say("   gaps:")
    any_gap = False
    for r in aln:
        g = runs([i + 1 for i, c in enumerate(r.seq) if c == "-"])
        if g:
            any_gap = True
            say(f"     {r.id}: columns {', '.join(f'{a}-{b}' if a != b else str(a) for a, b in g)}")
    if not any_gap:
        say("     none")
    longest = sorted(((e - s + 1, s, e) for s, e in runs(conserved)), reverse=True)[:5]
    say("   longest uninterrupted conserved stretches: " + "; ".join(f"{n} cols ({s}-{e})" for n, s, e in longest))
    cons = set(conserved)
    say("   fully conserved columns per block of 60:")
    for s in range(1, L + 1, 60):
        e = min(s + 59, L)
        say(f"     columns {s:>3}-{e:>3}: {sum(1 for c in range(s, e + 1) if c in cons)}/{e - s + 1}")

    # plot
    W = 30
    flags = [1 if (i + 1) in cons else 0 for i in range(L)]
    xs = [i + 1 + W / 2 for i in range(L - W + 1)]
    ys = [100 * sum(flags[i:i + W]) / W for i in range(L - W + 1)]
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot(xs, ys, color="#4C78A8")
    for r in aln:
        for a, b in runs([i + 1 for i, c in enumerate(r.seq) if c == "-"]):
            ax.axvspan(a, b, color="#E45756", alpha=0.4)
    ax.set(xlabel="Alignment column", ylabel="Fully conserved columns (%)", ylim=(0, 100), xlim=(1, L),
           title="Conservation along the alignment (30-column window, red = gap)")
    fig.tight_layout()
    fig.savefig(out / "conservation_plot.png", dpi=150)
    plt.close(fig)

    # text view
    lines = []
    for s in range(0, L, 60):
        e = min(s + 60, L)
        lines.append(f"columns {s + 1}-{e}")
        lines += [f"{r.id[-1]:<3}{str(r.seq[s:e])}" for r in aln]
        lines.append("   " + "".join("*" if (i + 1) in cons else " " for i in range(s, e)))
        lines.append("")
    (out / "rvx1_alignment_view.txt").write_text("\n".join(lines))


# ---------------------------------------------------------------- 3. trees
def draw_tree(tree, title, xlabel, path, branch_labels=True):
    fig, ax = plt.subplots(figsize=(9, 5))
    kw = {"branch_labels": (lambda c: f"{c.branch_length:.3f}" if c.branch_length else None)} if branch_labels else {}
    Phylo.draw(tree, axes=ax, do_show=False, label_func=lambda c: c.name if c.is_terminal() else None, **kw)
    ax.set(title=title, xlabel=xlabel, ylabel="", yticks=[])
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def tree_step(aln, pairwise, out):
    dm = DistanceCalculator("identity").get_distance(aln)
    names = dm.names
    say()
    say("3. DISTANCE MATRIX (1 - identical columns / alignment length)")
    say("   " + " " * 10 + "".join(f"{n[-1]:>8}" for n in names))
    for i, n in enumerate(names):
        say(f"   {n:<10}" + "".join(f"{dm[i, j]:>8.3f}" for j in range(len(names))))
    with open(out / "distance_matrix.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([""] + names)
        for i, n in enumerate(names):
            w.writerow([n] + [round(dm[i, j], 6) for j in range(len(names))])

    ok = all(abs(dm["SYN_HOM_" + r["pair"][0], "SYN_HOM_" + r["pair"][2]]
                 - (1 - r["identical"] / r["alignment_length"])) < 1e-9 for r in pairwise)
    say(f"   consistency check, tree distance = 1 - pairwise identity for the 3 pairs: {'OK' if ok else 'DIFFERENT'}"
        + ("" if ok else " (expected if the MSA places gaps differently from the pairwise alignments)"))

    nj = DistanceTreeConstructor().nj(dm)
    nj.root_at_midpoint()                      # only to draw it; NJ itself is unrooted
    nj.ladderize()
    up = DistanceTreeConstructor().upgma(dm)
    up.ladderize()
    draw_tree(nj, "RVX1 neighbour-joining tree (midpoint-rooted for display)",
              "Identity distance (about substitutions per site, not time)", out / "rvx1_nj_tree.png")
    draw_tree(up, "RVX1 UPGMA tree (cross-check)", "Identity distance (UPGMA assumes a constant rate)",
              out / "rvx1_upgma_tree.png", branch_labels=False)
    Phylo.write(nj, out / "rvx1_nj_tree.nwk", "newick")
    Phylo.write(up, out / "rvx1_upgma_tree.nwk", "newick")
    say()
    say("   Neighbour-joining tree (Newick): " + (out / "rvx1_nj_tree.nwk").read_text().strip())
    say("   UPGMA tree (Newick):             " + (out / "rvx1_upgma_tree.nwk").read_text().strip())


def main():
    ap = argparse.ArgumentParser(description="Run the whole RVX1 alignment and tree pipeline.")
    ap.add_argument("--aligner", help="path to the muscle or clustalo program (default: look on PATH)")
    ap.add_argument("--out", default="results_rerun", help="output folder (default: results_rerun)")
    args = ap.parse_args()
    out = (ROOT / args.out) if not Path(args.out).is_absolute() else Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    records = {r.id: r for r in SeqIO.parse(FASTA, "fasta")}
    say(f"Input: {FASTA.name}, {len(records)} sequences ({', '.join(f'{k[-1]}={len(v.seq)}' for k, v in records.items())})")
    say()
    pw = pairwise_step(records, out)
    aln, tool = msa_step(records, args.aligner, out)
    analyse_alignment(aln, tool, out)
    tree_step(aln, pw, out)
    (out / "run_summary.txt").write_text("\n".join(summary) + "\n")
    print(f"\nAll results saved in: {out}")


if __name__ == "__main__":
    main()
