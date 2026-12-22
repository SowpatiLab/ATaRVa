"""Adaptive SNV window: phase with --snp-dist first; if the locus is not SNV-phased, retry with --snp-dist-max.
Guard: a retry that phases a homopolymer into two alleles 1 bp apart is undone and the locus goes to the length genotyper.
"""
from types import SimpleNamespace

from ATARVA import genotype_utils
from ATARVA.genotype_utils import PHASING_FIELDS


def _cooper(snp_dist=3000, snp_dist_max=8000, motif_length=1):
    locus = SimpleNamespace(chrom="chr1", start=10_000, end=10_020, motif="A" * motif_length, motif_length=motif_length)
    locus_data = SimpleNamespace(is_genotyped=False, skip_code=None, hap_read_sets=None, hap_alen_sets=None,
                                 phase_mode=None, hap_category=None, n_phasing_snps=0, phasing_snp_quals=None,
                                 read_aseqs={i: ("A" * 20,) for i in range(6)})
    args = SimpleNamespace(snp_dist=snp_dist, snp_dist_max=snp_dist_max, amplicon=False)
    return SimpleNamespace(args=args, haploid=False, logger=None, cooper_loci_info={"k": locus}, cooper_loci_data={"k": locus_data},
                           poa_aligner=None, cooper_sorted_snps=[], cooper_snp_data={})


def _install(monkeypatch, phase_at, alt_lengths=(20, 21)):
    """fake haplocluster_reads: phases only when called with a window in phase_at; length genotyper records calls."""
    calls = {"windows": [], "length": 0}

    def fake_hc(cooper, locus_key, snp_dist):
        calls["windows"].append(snp_dist)
        ld = cooper.cooper_loci_data[locus_key]
        if snp_dist in phase_at:
            ld.is_genotyped, ld.hap_read_sets, ld.phase_mode, ld.n_phasing_snps = True, ([0, 1, 2], [3, 4, 5]), 'snp', 2
            ld.hap_alen_sets = ([20, 20, 20], [21, 21, 21])
            return 9_000
        ld.is_genotyped, ld.skip_code = False, 1
        return -1

    def fake_length(cooper, locus_key):
        calls["length"] += 1

    lens = iter(alt_lengths * 10)
    monkeypatch.setattr(genotype_utils, "haplocluster_reads", fake_hc)
    monkeypatch.setattr(genotype_utils, "length_genotyper_hdbscan", fake_length)
    monkeypatch.setattr(genotype_utils, "alt_sequence", lambda *a, **k: ("A", next(lens)))
    monkeypatch.setattr(genotype_utils, "write_heterozygous_call", lambda *a, **k: None)
    monkeypatch.setattr(genotype_utils, "calculate_methylation", lambda *a, **k: None)
    return calls


def test_retry_with_wide_window_when_first_fails(monkeypatch):
    calls = _install(monkeypatch, phase_at={8000}, alt_lengths=(20, 25))
    cooper = _cooper()
    assert genotype_utils.phase_with_snps(cooper, "k") == 9_000
    assert calls["windows"] == [3000, 8000]
    assert cooper.cooper_loci_data["k"].is_genotyped


def test_no_retry_when_first_window_phases(monkeypatch):
    calls = _install(monkeypatch, phase_at={3000, 8000}, alt_lengths=(20, 21))
    assert genotype_utils.phase_with_snps(_cooper(), "k") == 9_000
    assert calls["windows"] == [3000]


def test_no_retry_when_max_not_larger(monkeypatch):
    calls = _install(monkeypatch, phase_at={8000})
    genotype_utils.analyse_genotype(_cooper(snp_dist_max=0), "k")
    assert calls["windows"] == [3000] and calls["length"] == 1


def test_guard_undoes_homopolymer_1bp_split(monkeypatch):
    calls = _install(monkeypatch, phase_at={8000}, alt_lengths=(20, 21))
    cooper = _cooper(motif_length=1)
    genotype_utils.analyse_genotype(cooper, "k")
    ld = cooper.cooper_loci_data["k"]
    assert calls["windows"] == [3000, 8000]
    assert calls["length"] == 1                                       # went to the length genotyper
    assert not ld.is_genotyped and ld.hap_read_sets is None and ld.phase_mode is None and ld.n_phasing_snps == 0


def test_guard_ignores_non_homopolymers(monkeypatch):
    calls = _install(monkeypatch, phase_at={8000}, alt_lengths=(20, 21))
    cooper = _cooper(motif_length=2)
    assert genotype_utils.phase_with_snps(cooper, "k") == 9_000
    assert cooper.cooper_loci_data["k"].is_genotyped


def test_guard_keeps_homopolymer_split_over_1bp(monkeypatch):
    calls = _install(monkeypatch, phase_at={8000}, alt_lengths=(20, 22))
    cooper = _cooper(motif_length=1)
    assert genotype_utils.phase_with_snps(cooper, "k") == 9_000
    assert cooper.cooper_loci_data["k"].is_genotyped


def test_guard_does_not_touch_first_window_calls(monkeypatch):
    calls = _install(monkeypatch, phase_at={3000}, alt_lengths=(20, 21))
    cooper = _cooper(motif_length=1)
    assert genotype_utils.phase_with_snps(cooper, "k") == 9_000
    assert calls["windows"] == [3000] and cooper.cooper_loci_data["k"].is_genotyped


def test_phasing_fields_cover_what_phasing_writes():
    import re, inspect
    from ATARVA import snp_utils
    written = set(re.findall(r"locus_data\.(\w+)\s*=", inspect.getsource(snp_utils)))
    assert written <= set(PHASING_FIELDS), written - set(PHASING_FIELDS)
