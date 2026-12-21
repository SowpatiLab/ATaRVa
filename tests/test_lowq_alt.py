"""A low-quality ALT base (below --snp-qual) is 'unknown' for that read: not an ALT vote, and not a REF vote either.

Before: the parsers skipped such a base and record_ref_snps then counted the read as REF at that SNP, which makes
homozygous-ALT SNPs look heterozygous on noisy reads. Now the parsers record the position in ReadInfo.lowq_snps,
record_ref_snps puts the read in SNP.unknown (still counted in cov), and haplocluster_reads keeps those reads out of
the allele sets while still counting them towards the coverage gates.
"""
from types import SimpleNamespace

import pytest

from ATARVA import snp_utils
from ATARVA.locus_utils import record_ref_snps
from ATARVA.structures import SNP

from test_indel_snp_mask import MODES, parse_alignment

NO_INDELS = [(0, 80)]          # read 100-180, locus 160-170 (158-172 with flanks): 165 is inside the repeat


@pytest.mark.parametrize('mode', MODES)
def test_parsers_record_low_quality_alts(mode):
    _, read = parse_alignment(mode, NO_INDELS, {116, 120, 165}, qual=19)
    assert read.snps == set()
    assert read.lowq_snps == {116, 120}                  # 165 is inside the repeat: excluded as before


@pytest.mark.parametrize('mode', MODES)
def test_high_quality_alts_not_recorded_as_low_quality(mode):
    _, read = parse_alignment(mode, NO_INDELS, {116, 120}, qual=30)
    assert read.snps == {116, 120} and read.lowq_snps == set()


@pytest.mark.parametrize('mode', MODES)
def test_haploid_reads_record_nothing(mode):
    _, read = parse_alignment(mode, NO_INDELS, {116, 120}, haploid=True, qual=19)
    assert read.lowq_snps == set()


@pytest.mark.parametrize('mode', MODES)
def test_low_quality_alt_is_unknown_not_ref(mode):
    cooper, read = parse_alignment(mode, NO_INDELS, {116, 120}, qual=19)
    for position in (116, 120, 130):                    # SNPs seen (high quality) on another read
        cooper.cooper_snp_data[position] = SNP(cov=1, sub={'C': {0}}, qual={0: 30})
        cooper.cooper_sorted_snps.add(position)
    for _ in range(2):                                  # recording twice must not double count
        record_ref_snps(cooper, {1}, 160, 170)
    for position in (116, 120):
        snp = cooper.cooper_snp_data[position]
        assert snp.unknown == {1} and snp.ref == set() and snp.cov == 2
    snp = cooper.cooper_snp_data[130]                   # read matches the reference here: REF vote as before
    assert snp.ref == {1} and snp.unknown == set() and snp.cov == 2


def test_unknown_reads_count_for_coverage_gate_but_not_alleles(monkeypatch):
    reads = list(range(10))
    pos = 10_100
    snp = SNP(cov=10, sub={'A': {0, 1, 2}}, qual={r: 30 for r in reads}, ref={3, 4}, unknown={5, 6, 7, 8, 9})
    cooper = SimpleNamespace(
        cooper_loci_info={'L': SimpleNamespace(start=10_000, end=10_020)},
        cooper_loci_data={'L': SimpleNamespace(depth=10, reads=reads, is_genotyped=False)},
        cooper_read_data={r: SimpleNamespace(snps={pos}) for r in reads},
        cooper_snp_data={pos: snp},
        args=SimpleNamespace(snp_dist=3000, snp_qual=20),
    )
    seen = {}

    def capture(cooper, locus, locus_data, sig_snp_data, ordered_sig_snps):
        seen.update({p: {a: sorted(r) for a, r in d['alleles'].items()} for p, d in sig_snp_data.items()})
        seen['cov'] = {p: d['cov'] for p, d in sig_snp_data.items()}
        return -1

    monkeypatch.setattr(snp_utils, 'qvalue_phasing', capture)
    monkeypatch.setattr(snp_utils, 'merge_snpreadsets', lambda *a: -1)
    snp_utils.haplocluster_reads(cooper, 'L', 3000)
    # called reads 5 < 0.6 x depth 10, but with the 5 unknown reads the position passes the gate
    assert seen[pos] == {'A': [0, 1, 2], 'r': [3, 4]}
    assert seen['cov'][pos] == 5                        # allele filters use called reads only
