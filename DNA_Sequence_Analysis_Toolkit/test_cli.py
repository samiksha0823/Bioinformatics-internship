"""Tests for the optional upgrade: --min-orf and the GC plot."""
import csv

from seqtools import longest_orf, main, parse_args

SEQ = "GGCTACCCAAATTTCATGG"   # reverse-strand ORF of 15 nt (positions 3-17)


def test_min_length_keeps_orf_when_long_enough():
    assert longest_orf(SEQ, min_length=15)["length_nt"] == 15


def test_min_length_rejects_short_orf():
    assert longest_orf(SEQ, min_length=16) is None


def test_default_has_no_minimum():
    assert longest_orf(SEQ) == longest_orf(SEQ, min_length=0)


def test_cli_arguments():
    a = parse_args(["in.fa", "out.csv", "--min-orf", "300", "--plot"])
    assert a.min_orf == 300 and a.plot == "results/gc_content.png"
    b = parse_args(["in.fa", "out.csv"])
    assert b.min_orf == 0 and b.plot is None


def test_main_writes_csv_and_plot(tmp_path):
    fasta = tmp_path / "t.fa"
    fasta.write_text(">A\nATGAAATAA\n>B\nATGCCC\n")
    out, png = tmp_path / "o.csv", tmp_path / "gc.png"
    main(str(fasta), str(out), min_orf=9, plot_path=str(png))
    rows = list(csv.DictReader(open(out)))
    assert rows[0]["orf_length_nt"] == "9" and rows[1]["orf_length_nt"] == "0"
    assert png.exists() and png.stat().st_size > 0
