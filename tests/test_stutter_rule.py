"""One-unit (stutter) rule in the length-only genotyper.

Two length clusters whose modal lengths differ by 1 bp or by one repeat unit are called homozygous when the minor
cluster holds less than T of the clustered reads (T = --hp-stutter-frac for homopolymers, --stutter-frac otherwise).
"""
from types import SimpleNamespace

import pytest

from ATARVA import length_utils
from ATARVA.length_utils import is_stutter_split

ARGS = SimpleNamespace(hp_stutter_frac=0.30, stutter_frac=0.25)


def split(major_len, minor_len, n_major, n_minor):
    return [major_len] * n_major, [minor_len] * n_minor


@pytest.mark.parametrize("motif_len, major, minor, n_major, n_minor, expected", [
    (1, 20, 21, 72, 28, True),     # homopolymer, 1 bp, minor 0.28 < 0.30
    (1, 20, 19, 69, 31, False),    # minor 0.31
    (1, 20, 22, 80, 20, False),    # 2 bp apart: not one unit
    (2, 20, 22, 76, 24, True),     # dinucleotide, one unit, 0.24 < 0.25
    (2, 20, 22, 72, 28, False),    # 0.28: above the non-homopolymer T
    (2, 20, 21, 76, 24, True),     # 1 bp apart also counts
    (4, 40, 48, 76, 24, False),    # two units apart
    (9, 90, 99, 76, 24, True),     # no motif-size limit
    (9, 90, 99, 72, 28, False),
])
def test_is_stutter_split(motif_len, major, minor, n_major, n_minor, expected):
    c1, c2 = split(major, minor, n_major, n_minor)
    assert is_stutter_split(motif_len, c1, c2, ARGS) is expected
    assert is_stutter_split(motif_len, c2, c1, ARGS) is expected      # cluster order does not matter


def test_exact_boundary_is_not_below():
    # 3 of 10 reads is exactly 0.30: not below T (0.3 * 10 is 3.0000000000000004 in floating point)
    assert not is_stutter_split(1, [20] * 7, [21] * 3, ARGS)
    assert not is_stutter_split(2, [20] * 3, [22] * 1, ARGS)          # 1 of 4 = 0.25


def test_zero_disables():
    off = SimpleNamespace(hp_stutter_frac=0.0, stutter_frac=0.0)
    assert not is_stutter_split(1, [20] * 90, [21] * 10, off)
    assert not is_stutter_split(2, [20] * 90, [22] * 10, off)


def test_modal_length_used_not_mean():
    # minor cluster spread 21-24 but modal at 21 -> one unit from the major mode 20
    c1 = [20] * 75
    c2 = [21] * 10 + [22] * 5 + [23] * 5 + [24] * 5
    assert is_stutter_split(1, c1, c2, ARGS)


def _run_hdbscan(monkeypatch, lengths, motif_len=1, haploid=False):
    """Run length_genotyper_hdbscan on synthetic homopolymer reads; capture what reaches _assign_genotype."""
    seen = {}

    def fake_assign(cooper, locus_key, locus_data, c1_idx, c2_idx, c1_lengths, c2_lengths, hap_read_sets, min_cluster_size):
        seen.update(n1=len(c1_idx), n2=len(c2_idx), min_cluster_size=min_cluster_size)

    monkeypatch.setattr(length_utils, "_assign_genotype", fake_assign)
    reads = list(range(len(lengths)))
    freq = {}
    for n in lengths: freq[n] = freq.get(n, 0) + 1
    locus_data = SimpleNamespace(
        reads=reads, read_alens={i: (n,) for i, n in enumerate(lengths)},
        read_aseqs={i: ("A" * n,) for i, n in enumerate(lengths)}, halen_frequency=freq,
        skip_code=None, gt_depth=None)
    locus = SimpleNamespace(chrom="chr1", start=100, end=120, motif="A", motif_length=motif_len)
    cooper = SimpleNamespace(
        args=SimpleNamespace(cluster_frac=0.2, hp_stutter_frac=0.30, stutter_frac=0.25),
        haploid=haploid, cooper_loci_data={"k": locus_data}, cooper_loci_info={"k": locus},
        ref=SimpleNamespace(fetch=lambda chrom, s, e: "A" * (e - s)))
    length_utils.length_genotyper_hdbscan(cooper, "k")
    return seen


def test_hdbscan_stutter_split_made_homozygous(monkeypatch):
    seen = _run_hdbscan(monkeypatch, [20] * 22 + [21] * 8)            # minor 8/30 = 0.27
    assert {seen["n1"], seen["n2"]} == {22, 8}, "setup: HDBSCAN should find the two length clusters"
    assert seen["min_cluster_size"] > 8                               # minor cluster no longer valid -> hom


def test_hdbscan_balanced_split_untouched(monkeypatch):
    seen = _run_hdbscan(monkeypatch, [20] * 15 + [21] * 15)
    assert {seen["n1"], seen["n2"]} == {15, 15}
    assert seen["min_cluster_size"] <= 15


def test_hdbscan_haploid_untouched(monkeypatch):
    seen = _run_hdbscan(monkeypatch, [20] * 22 + [21] * 8, haploid=True)
    assert {seen["n1"], seen["n2"]} == {22, 8}
    assert seen["min_cluster_size"] <= 8
