"""Speed-path tests: the faster code paths must keep the existing behaviour.

- consensus_seq_poa: when all read lengths are equal, HDBSCAN outlier scores are all 0 and
  nothing is filtered, so the fit is skipped; with differing lengths the filter still runs.
- haplocluster_reads: SNP selection for a locus (window bounds are strict, coverage >= 3,
  base-quality and min-coverage checks) is pinned via the inputs handed to the phasing step.
"""
from types import SimpleNamespace

import pyabpoa as pa
import pytest

import ATARVA.consensus as consensus
import ATARVA.snp_utils as snp_utils

CAG = "CAG" * 10


@pytest.fixture(scope="module")
def aligners():
    return {"MF": pa.msa_aligner(cons_algrm="MF"), "HB": pa.msa_aligner(cons_algrm="HB")}


class NoHDBSCAN:
    def __init__(self, *a, **k):
        raise AssertionError("HDBSCAN must not be fitted here (equal lengths or a dominant length)")


@pytest.mark.parametrize("n", [2, 3, 6, 7, 15])
def test_consensus_equal_lengths_skips_hdbscan(aligners, monkeypatch, n):
    seqs = [CAG] * (n - 1) + ["CAG" * 9 + "CAA"]          # same length, one substitution
    expected = consensus.consensus_seq_poa(list(seqs), False, aligners)
    monkeypatch.setattr(consensus, "HDBSCAN", NoHDBSCAN)
    assert consensus.consensus_seq_poa(list(seqs), False, aligners) == expected
    if n > 2:                                              # with 2 reads POA has no majority
        assert expected == CAG


def test_consensus_differing_lengths_still_filters(aligners):
    # a read 1 bp longer than the rest gets outlier score NaN and is dropped (current behaviour)
    seqs = [CAG] * 6 + [CAG + "C"]
    assert consensus.consensus_seq_poa(seqs, False, aligners) == CAG


@pytest.mark.parametrize("n", range(2, 61))
def test_hdbscan_scores_zero_for_equal_lengths(n):
    """The premise of the skip: equal lengths give all-zero outlier scores for any read count."""
    import warnings
    import numpy as np
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        scores = consensus.HDBSCAN(min_cluster_size=max(2, int(0.7 * n)), allow_single_cluster=True) \
            .fit(np.full((n, 1), 30)).outlier_scores_
    assert all(s <= 0.9 for s in scores)


# ---------------------------------------------------------------- haplocluster_reads

START, END, DIST = 10_000, 10_030, 100
READS = list(range(10))


def snp(alt_reads, ref_reads, qual=30, cov=None):
    return SimpleNamespace(sub={"A": set(alt_reads)}, ref=set(ref_reads), unknown=set(),
                           qual={r: qual for r in READS},
                           cov=len(alt_reads) + len(ref_reads) if cov is None else cov)


def make_cooper():
    half_a, half_b = READS[:5], READS[5:]
    snp_data = {
        START - DIST:     snp(half_a, half_b),            # on the left bound: excluded (strict)
        START - DIST + 1: snp(half_a, half_b),            # just inside: kept
        END + DIST - 1:   snp(READS[:4], READS[4:]),      # just inside right bound: kept
        END + DIST:       snp(half_a, half_b),            # on the right bound: excluded
        10_050:           snp(half_a, half_b, cov=2),     # cov < 3: excluded
        10_070:           snp(half_a, half_b, qual=10),   # ALT base quality <= snp_qual: skipped
        10_080:           snp(READS[:2], READS[2:4]),     # locus coverage 4 < 5: dropped
        10_090:           snp(READS[:6], READS[6:]),      # kept
        50_000:           snp(half_a, half_b),            # far away: excluded
    }
    read_snps = {r: set(snp_data) | {10_060} for r in READS}   # 10_060: on reads, not in snp_data
    return SimpleNamespace(
        cooper_loci_info={"L": SimpleNamespace(start=START, end=END)},
        cooper_loci_data={"L": SimpleNamespace(depth=len(READS), reads=list(READS), is_genotyped=False)},
        cooper_read_data={r: SimpleNamespace(snps=read_snps[r]) for r in READS},
        cooper_snp_data=snp_data,
        args=SimpleNamespace(snp_dist=DIST, snp_qual=20),
    )


def test_haplocluster_snp_selection(monkeypatch):
    calls = []

    def capture(name):
        def f(cooper, locus, locus_data, sig_snp_data, ordered_sig_snps):
            calls.append((name, list(ordered_sig_snps),
                          {p: {a: sorted(r) for a, r in d["alleles"].items()} for p, d in sig_snp_data.items()}))
            return 123
        return f

    monkeypatch.setattr(snp_utils, "qvalue_phasing", capture("qvalue"))
    monkeypatch.setattr(snp_utils, "merge_snpreadsets", capture("merge"))
    assert snp_utils.haplocluster_reads(make_cooper(), "L", DIST) == 123

    kept = [10_090, START - DIST + 1, END + DIST - 1]      # sorted by cov + max ALT cov (10+6, 10+5, 10+4)
    alleles = {
        START - DIST + 1: {"A": READS[:5], "r": READS[5:]},
        END + DIST - 1:   {"A": READS[:4], "r": READS[4:]},
        10_090:           {"A": READS[:6], "r": READS[6:]},
    }
    assert calls[0] == ("qvalue", kept, alleles)
    # balanced tiers: 0.3-0.7 keeps all three (4/10, 5/10, 6/10 are inside)
    assert calls[1] == ("merge", kept, alleles)


# ---------------------------------------------------------------- consensus length filter: majority bypass

import itertools
import random
import warnings

import numpy as np


def reference_filter(seqs, seq_lens):
    """The consensus length filter as of d51bdd9: HDBSCAN outlier scores, keep score <= 0.9."""
    clusterer = consensus.HDBSCAN(min_cluster_size=max(2, int(0.7 * len(seq_lens))),
                                  allow_single_cluster=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        scores = clusterer.fit(np.array(seq_lens).reshape(-1, 1)).outlier_scores_
    kept = [s for s, sc in zip(seqs, scores) if sc <= 0.9]
    return kept if len(kept) >= 2 else seqs


def check_same(lens):
    seqs = list(range(len(lens)))                  # read ids, so order and identity are compared
    assert consensus.filter_length_outliers(seqs, lens) == reference_filter(seqs, lens), lens


def test_length_filter_matches_hdbscan_exhaustive():
    rng = random.Random(1)
    for n in range(2, 31):
        for combo in itertools.combinations_with_replacement((30, 31, 36), n):
            lens = list(combo)
            check_same(lens)
            rng.shuffle(lens)
            check_same(lens)


def test_length_filter_matches_hdbscan_random():
    rng = random.Random(2)
    for _ in range(2000):
        n = rng.randint(2, 60)
        spread = rng.choice((1, 2, 3, 10, 50))
        lens = [100 + rng.randint(-spread, spread) for _ in range(n)]
        if rng.random() < 0.5:                     # plant a dominant length near the threshold
            m = max(2, int(0.7 * n))
            k = min(n, max(1, m + rng.choice((-1, 0, 1, 2))))
            lens[:k] = [100] * k
            rng.shuffle(lens)
        check_same(lens)


@pytest.mark.parametrize("lens", [
    [30] * 3 + [31],
    [30] * 7 + [31, 29],
    [30] * 14 + [31],
    [30] * 15 + [45],
])
def test_dominant_length_skips_hdbscan(aligners, monkeypatch, lens):
    seqs = ["A" * l for l in lens]
    seqs = [s[:-1] + "C" if i % 2 else s for i, s in enumerate(seqs)]   # some variation for POA
    expected = consensus.consensus_seq_poa(list(seqs), False, aligners)
    monkeypatch.setattr(consensus, "HDBSCAN", NoHDBSCAN)
    assert consensus.consensus_seq_poa(list(seqs), False, aligners) == expected


@pytest.mark.parametrize("lens, fits", [
    ([30] * 7 + [31, 32, 29], 1),    # n=10, m=7: 7 copies is not dominant (needs m+1 = 8)
    ([30] * 8 + [31, 29], 0),        # 8 copies: dominant, no fit
    ([30, 31], 1),                   # n=2: m+1 = 3 is unreachable
])
def test_threshold_boundary(monkeypatch, lens, fits):
    real, calls = consensus.HDBSCAN, []

    def counting(*a, **k):
        calls.append(1)
        return real(*a, **k)

    monkeypatch.setattr(consensus, "HDBSCAN", counting)
    seqs = list(range(len(lens)))
    kept = consensus.filter_length_outliers(seqs, lens)
    assert len(calls) == fits
    assert kept == reference_filter(seqs, lens)
