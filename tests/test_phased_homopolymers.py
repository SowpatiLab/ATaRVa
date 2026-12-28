"""Homopolymer alleles at loci whose reads were separated by SNPs: lengths from the error model, sequence from the consensus."""
import math
from types import SimpleNamespace

import pytest

from ATARVA import genotype_utils
from ATARVA import length_model as lm
from tests.test_length_model import rates                       # noqa: F401 (fixture: 60% of reads are exact)


# --- changing the length of a run ---

@pytest.mark.parametrize("seq, length, expected", [
    ("AAAAA", 7, "AAAAAAA"),
    ("AAAAA", 3, "AAA"),
    ("AAAAA", 5, "AAAAA"),
    ("AAAAGAAAAAAAA", 15, "AAAAGAAAAAAAAAA"),                    # only the longest run changes
    ("AAAAGAAAAAAAA", 11, "AAAAGAAAAAA"),
    ("AAAGAAA", 8, "AAAAGAAA"),                                  # equal runs: the first one
    ("AAAAG", 0, "<DEL>"),
    ("<DEL>", 4, "AAAA"),
    ("<DEL>", 0, "<DEL>"),
])
def test_resize_run(seq, length, expected):
    assert lm.resize_run(seq, "A", length) == expected


@pytest.mark.parametrize("seq, length", [("CCAAGG", 3), ("CCCC", 6)])
def test_resize_run_gives_up(seq, length):
    assert lm.resize_run(seq, "A", length) is None               # too few bases to remove, or no run at all


# --- alleles of two read groups ---

def test_noisy_reads_of_one_length_become_homozygous(rates):
    alleles = lm.phased_alleles("A", ("A" * 14, "A" * 15), [[15] * 6 + [14] * 7, [15] * 10 + [14] * 2, []], rates)
    assert alleles == ("A" * 15, "A" * 15)


def test_real_1bp_difference_stays_heterozygous(rates):
    alleles = lm.phased_alleles("A", ("A" * 15, "A" * 16), [[15] * 12 + [14] * 2, [16] * 12 + [15] * 2, []], rates)
    assert alleles == ("A" * 15, "A" * 16)


def test_alleles_keep_the_group_order(rates):
    alleles = lm.phased_alleles("A", ("A" * 18, "A" * 12), [[18] * 10, [12] * 10, [12, 18]], rates)
    assert alleles == ("A" * 18, "A" * 12)


def test_interruption_survives(rates):
    old = ("AAAAAGAAAAAAAAA", "A" * 15)
    alleles = lm.phased_alleles("A", old, [[16] * 9 + [15] * 3, [16] * 9 + [15] * 3, []], rates)
    assert alleles == ("AAAAAGAAAAAAAAAA", "A" * 16)


def errors(rates, base, length):
    f = rates.log_prob(base, length)
    return {d: math.exp(f(length + d)) for d in range(-3, 4)}


def test_errors_of_all_long_runs_add_up(rates):
    one   = errors(rates, "A", 8)
    total = errors(lm.InterruptedRates(rates, "A", "A" * 8 + "G" + "A" * 8), "A", 17)
    assert total[0] == pytest.approx(sum(one[d] * one[-d] for d in one), abs=0.002)
    assert total[-1] == pytest.approx(sum(one[d] * one[-1 - d] for d in range(-3, 3)), abs=0.002)
    assert sum(math.exp(p) for p in lm.InterruptedRates(rates, "A", "A" * 8 + "G" + "A" * 8)._table("A", 8)) == pytest.approx(1)


def test_short_runs_and_other_bases_add_no_errors(rates):
    interrupted = lm.InterruptedRates(rates, "A", "AAAACT" + "A" * 9)
    assert errors(interrupted, "A", 15) == pytest.approx(errors(rates, "A", 9))
    assert errors(interrupted, "A", 17) == pytest.approx(errors(rates, "A", 11))     # the longest run changes
    assert errors(interrupted, "A", 5) == pytest.approx(errors(rates, "A", 5))       # no room for the other bases


def test_which_rates_are_used(rates):
    pure, one = "A" * 17, "A" * 8 + "G" + "A" * 8
    assert lm.repeat_rates("A", (pure, pure), rates) is rates
    assert lm.repeat_rates("A", ("<DEL>", pure), rates) is rates
    assert lm.repeat_rates("A", (pure, one), rates) is rates                         # different interruptions: whole length
    assert isinstance(lm.repeat_rates("A", (one, one), rates), lm.InterruptedRates)


def test_interrupted_alleles_with_noisy_reads_stay_homozygous(rates):
    old = ("A" * 8 + "G" + "A" * 8,) * 2
    assert lm.phased_alleles("A", old, [[17] * 7 + [18], [17] * 11 + [18] * 5, []], rates) == old


def test_deleted_allele(rates):
    assert lm.phased_alleles("A", ("CAAAAAAA", "A" * 8), [[0] * 9 + [8], [8] * 20, []], rates) == ("<DEL>", "A" * 8)
    interrupted = ("AAACAAAA",) * 2                              # the reads without sequence must not leave a stray C
    assert lm.phased_alleles("A", interrupted, [[0] * 9 + [8], [8] * 20, []], rates) == ("<DEL>", "AAACAAAA")


def test_run_that_cannot_be_edited_keeps_both_alleles(rates):
    old = ("CCAACC", "A" * 12)
    assert lm.phased_alleles("A", old, [[3] * 10 + [6], [12] * 10, []], rates) == old


def test_all_reads_alike(rates):
    assert lm.phased_alleles("T", ("T" * 9, "T" * 9), [[9] * 5, [9] * 5, []], rates) == ("T" * 9, "T" * 9)


# --- use in analyse_genotype ---

def run_locus(monkeypatch, hp_rates, motif="A"):
    lengths = [14] * 7 + [15] * 6 + [15] * 10 + [14] * 2 + [15]                # reads 0-12, 13-24, one ungrouped
    data = SimpleNamespace(
        is_genotyped=False, skip_code=None, hap_read_sets=None, hap_alen_sets=None, phase_mode=None, hap_category=None,
        n_phasing_snps=0, phasing_snp_quals=None, reads=list(range(26)), read_names=None, read_methylation={},
        read_aseqs={i: ("A" * n,) for i, n in enumerate(lengths)}, read_alens={i: [n, n] for i, n in enumerate(lengths)},
        gt_aseqs=(None, None), gt_alens=(None, None), hap_meth_data=(None, None), gt_arange=(None, None), gt_ucluster=(None, None))
    locus = SimpleNamespace(chrom="chr1", start=100, end=115, motif=motif, motif_length=len(motif))
    args = SimpleNamespace(snp_dist=3000, snp_dist_max=8000, amplicon=False, haplotag=None, decompose=False, detailed=False,
                           hp_rates=hp_rates)
    cooper = SimpleNamespace(args=args, haploid=False, logger=None, cooper_loci_info={"k": locus}, cooper_loci_data={"k": data},
                             poa_aligner={}, cooper_sorted_snps=[], cooper_snp_data={})

    def phase(cooper, key, dist):
        data.is_genotyped, data.phase_mode, data.n_phasing_snps = True, "snp", 2
        data.hap_read_sets = (list(range(13)), list(range(13, 25)))
        data.hap_alen_sets = tuple([lengths[i] for i in g] for g in data.hap_read_sets)
        return -1
    meth = []
    monkeypatch.setattr(genotype_utils, "haplocluster_reads", phase)
    monkeypatch.setattr(genotype_utils, "write_heterozygous_call", lambda *a: None)
    monkeypatch.setattr(genotype_utils, "calculate_methylation", lambda c, reads, m, alt: meth.append(alt))
    genotype_utils.analyse_genotype(cooper, "k")
    return data, meth


def test_analyse_genotype_uses_the_model(monkeypatch, rates):
    plain, _ = run_locus(monkeypatch, None)
    assert plain.gt_alens == (14, 15)                                           # today's call
    data, meth = run_locus(monkeypatch, rates)
    assert data.gt_aseqs == ("A" * 15,) * 2 and data.gt_alens == (15, 15)
    assert meth == list(data.gt_aseqs)                                          # methylation sees the reported sequence
    for field in ("hap_read_sets", "gt_arange", "gt_ucluster", "n_phasing_snps"):
        assert getattr(data, field) == getattr(plain, field)


def test_other_motifs_do_not_use_the_model(monkeypatch, rates):
    plain, _ = run_locus(monkeypatch, None, motif="AA")
    data, _ = run_locus(monkeypatch, rates, motif="AA")
    assert data.gt_aseqs == plain.gt_aseqs


def test_deleted_allele_has_length_zero(monkeypatch, rates):
    monkeypatch.setattr(genotype_utils, "phased_alleles", lambda *a: ("<DEL>", "A" * 15))
    data, _ = run_locus(monkeypatch, rates)
    assert data.gt_alens == (0, 15)
