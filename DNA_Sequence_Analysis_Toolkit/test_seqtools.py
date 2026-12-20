"""Tests you can check by hand. They fail until seqtools.py is finished.   pytest -q"""
from seqtools import gc_content, longest_orf, reverse_complement, translate


def test_gc_content():
    assert gc_content("GGCCAATT") == 50.0
    assert gc_content("atgc") == 50.0
    assert gc_content("") == 0.0


def test_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("AAACCC") == "GGGTTT"


def test_translate():
    assert translate("ATGGCCTAA") == "MA*"
    assert translate("ATGGCCTAA", to_stop=True) == "MA"
    assert translate("ATGTTTGG") == "MF"   # the last two bases are not a full codon


def test_longest_orf_forward():
    # CC ATG AAA TTT GGG TAG CC  -> ORF at bases 3..17
    orf = longest_orf("CCATGAAATTTGGGTAGCC")
    assert orf["strand"] == "+"
    assert (orf["start"], orf["end"]) == (3, 17)
    assert orf["length_nt"] == 15
    assert orf["protein"] == "MKFG"


def test_longest_orf_reverse_strand():
    # the same ORF, written on the other strand
    orf = longest_orf("GGCTACCCAAATTTCATGG")
    assert orf["strand"] == "-"
    assert (orf["start"], orf["end"]) == (3, 17)
    assert orf["protein"] == "MKFG"


def test_no_orf():
    assert longest_orf("CCCCCCCCC") is None
