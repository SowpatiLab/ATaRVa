"""Homopolymers whose reads no SNP separates: the error model decides between one and two lengths."""
from types import SimpleNamespace

import pytest

from ATARVA import genotype_utils, length_utils
from ATARVA import length_model as lm
from tests.test_length_model import rates                       # noqa: F401 (fixture: 60% of reads are exact)


def genotype(monkeypatch, hp_rates, reads, motif="A", **options):
    """Run analyse_genotype on a locus without SNPs. reads: sequences, or lengths of pure A runs."""
    seqs = ["A" * r if isinstance(r, int) else r for r in reads]
    data = SimpleNamespace(
        is_genotyped=False, skip_code=None, hap_read_sets=None, hap_alen_sets=None, phase_mode=None, hap_category=2,
        n_phasing_snps=0, phasing_snp_quals=None, reads=list(range(len(seqs))), depth=len(seqs), read_names=None, read_methylation={},
        read_aseqs={i: (s,) for i, s in enumerate(seqs)}, read_alens={i: [len(s), len(s)] for i, s in enumerate(seqs)},
        halen_frequency={}, gt_aseqs=(None, None), gt_alens=(None, None), hap_meth_data=(None, None),
        gt_arange=(None, None), gt_ucluster=(None, None))
    locus = SimpleNamespace(chrom="chr1", start=100, end=115, motif=motif, motif_length=len(motif))
    args = SimpleNamespace(snp_dist=3000, snp_dist_max=8000, amplicon=False, haplotag=None, decompose=False, detailed=False,
                           hp_rates=hp_rates)
    haploid = options.get("haploid", False)
    cooper = SimpleNamespace(args=args, haploid=haploid, logger=None, cooper_loci_info={"k": locus}, cooper_loci_data={"k": data},
                             poa_aligner={}, cooper_sorted_snps=[], cooper_snp_data={})
    calls = []
    monkeypatch.setattr(genotype_utils, "haplocluster_reads", lambda *a: -1)
    monkeypatch.setattr(genotype_utils, "length_genotyper_hdbscan", lambda *a: calls.append("hdbscan"))
    monkeypatch.setattr(genotype_utils, "length_genotyper", lambda *a: calls.append("haploid"))
    monkeypatch.setattr(length_utils, "calculate_methylation", lambda c, reads, m, alt: ("meth", alt))
    monkeypatch.setattr(length_utils, "write_homozygous_call", lambda *a: calls.append("hom"))
    monkeypatch.setattr(length_utils, "write_heterozygous_call", lambda *a: calls.append("het"))
    genotype_utils.analyse_genotype(cooper, "k")
    return data, calls


def test_noise_around_one_length_is_homozygous(monkeypatch, rates):
    data, calls = genotype(monkeypatch, rates, [15] * 14 + [14] * 7 + [16] * 3 + [13])
    assert calls == ["hom"] and data.is_genotyped
    assert data.gt_aseqs[0] == "A" * 15 and data.gt_alens[0] == 15
    assert sorted(data.hap_read_sets[0]) == list(range(25))
    assert data.hap_meth_data[0] == ("meth", "A" * 15)


def test_two_clear_lengths_are_heterozygous(monkeypatch, rates):
    data, calls = genotype(monkeypatch, rates, [18] * 11 + [17] * 2 + [12] * 12 + [11] * 2)
    assert calls == ["het"]
    assert data.gt_aseqs == ("A" * 12, "A" * 18)
    assert [sorted(g) for g in data.hap_read_sets] == [list(range(13, 27)), list(range(13))]
    assert [sorted(g) for g in data.hap_alen_sets] == [[11] * 2 + [12] * 12, [17] * 2 + [18] * 11]


def test_gain_decides_between_one_and_two_lengths(monkeypatch, rates):
    reads = [15] * 14 + [17] * 6
    gain = lm.score_lengths("A", [{15: 14, 17: 6}], rates).gain
    monkeypatch.setattr(lm, "UNPHASED_GAIN", gain - 0.1)
    assert genotype(monkeypatch, rates, reads)[1] == ["het"]
    monkeypatch.setattr(lm, "UNPHASED_GAIN", gain + 0.1)
    assert genotype(monkeypatch, rates, reads)[1] == ["hom"]


def test_length_comes_from_the_model_not_the_consensus(monkeypatch, rates):
    monkeypatch.setattr(length_utils, "alt_sequence", lambda *a, **k: ["A" * 14, 14])
    data, _ = genotype(monkeypatch, rates, [15] * 14 + [14] * 5)
    assert data.gt_aseqs[0] == "A" * 15


def test_interruption_survives(monkeypatch, rates):
    data, calls = genotype(monkeypatch, rates, ["AAAAAGAAAAAAAAA"] * 12 + ["AAAAAGAAAAAAAA"] * 5)
    assert calls == ["hom"] and data.gt_aseqs[0] == "AAAAAGAAAAAAAAA"


def test_several_runs_need_more_evidence_for_two_lengths(rates):
    reads = [27] * 13 + [26] * 9
    runs  = "A" * 9 + "G" + "A" * 9 + "G" + "A" * 7
    def gain(r):
        return lm.score_lengths("A", [{27: 13, 26: 9}], r).gain
    assert gain(lm.InterruptedRates(rates, "A", runs)) < gain(lm.InterruptedRates(rates, "A", "A" * 9 + "GC" * 9))
    assert lm.unphased_lengths("A", runs, reads, rates)[0] == (27, 27)


def test_deleted_alleles(monkeypatch, rates):
    data, calls = genotype(monkeypatch, rates, [0] * 12 + [15] * 12)
    assert calls == ["het"] and data.gt_aseqs == ("<DEL>", "A" * 15) and data.gt_alens == (0, 15)
    data, calls = genotype(monkeypatch, rates, [0] * 12)
    assert calls == ["hom"] and data.gt_aseqs[0] == "<DEL>" and data.gt_alens[0] == 0
    data, calls = genotype(monkeypatch, rates, [0] * 12 + ["AAACAAAA"] * 12)
    assert data.gt_aseqs == ("<DEL>", "AAACAAAA")


def test_every_read_is_used_once_and_no_group_is_empty():
    skewed = lm.LengthRates({("AT", n): [0.0] * (lm.MAX_ERROR - 1) + [90.0, 10.0] + [0.0] * (lm.N_BINS - lm.MAX_ERROR - 1)
                             for n in range(7, 40)})             # nearly every read is 1 bp short
    groups = lm.split_reads("A", [14] * 10 + [15] * 10, (14, 15), skewed)
    assert all(groups) and sorted(groups[0] + groups[1]) == list(range(20))


def test_two_reads_are_not_enough(monkeypatch, rates):
    data, calls = genotype(monkeypatch, rates, [15, 15])
    assert calls == [] and not data.is_genotyped and data.skip_code == 0


@pytest.mark.parametrize("options, expected", [
    (dict(motif="AA"), "hdbscan"), (dict(haploid=True), "haploid"), (dict(off=True), "hdbscan")])
def test_other_loci_keep_their_genotyper(monkeypatch, rates, options, expected):
    options = dict(options)
    used = None if options.pop("off", False) else rates
    assert genotype(monkeypatch, used, [16] * 12, **options)[1] == [expected]
