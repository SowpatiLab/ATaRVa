"""Equivalent alignment encodings must exclude the same SNP evidence near indels."""
import random
from types import SimpleNamespace

import pysam
import pytest
from sortedcontainers import SortedList

from ATARVA.cigar_utils import parse_cigar
from ATARVA.cstag_utils import parse_cstag
from ATARVA.locus_utils import record_ref_snps
from ATARVA.md_utils import mask_indel_snps
from ATARVA.structures import ExtendedRead, LocusInfo, ReadInfo, ReadLocusInfo, SNP


MODES = ['cigar_m', 'cigar_x', 'cigar_x_md', 'md', 'cs_short', 'cs_long']
CASES = [
    ('insertion', [(0, 20), (1, 2), (0, 60)],
     {116, 117, 118, 119, 120, 121, 122, 123, 124}, {116, 124}, set(range(117, 124))),
    ('deletion', [(0, 20), (2, 2), (0, 58)],
     {116, 117, 118, 119, 122, 123, 124, 125, 126}, {116, 126}, set(range(117, 126))),
    ('overlapping_masks', [(0, 20), (1, 2), (0, 2), (2, 3), (0, 55)],
     {116, 117, 119, 120, 121, 125, 128, 129}, {116, 129}, set(range(117, 129))),
    ('softclips', [(4, 5), (0, 20), (1, 2), (0, 60), (4, 4)],
     {116, 117, 119, 120, 123, 124}, {116, 124}, set(range(117, 124))),
    ('no_indels', [(0, 80)], {116, 120, 165}, {116, 120}, set()),
]


def encode_alignment(operations, snps, long_cs=False, start=100):
    """Generate mutually consistent sequence, extended CIGAR, MD, and CS tags."""
    rpos = start
    query, extended, md, cs = [], [], [], []
    md_matches = cs_matches = 0

    def append_cigar(op, length):
        if extended and extended[-1][0] == op:
            extended[-1] = (op, extended[-1][1] + length)
        else:
            extended.append((op, length))

    def flush_cs():
        nonlocal cs_matches
        if cs_matches:
            cs.append('=' + 'a' * cs_matches if long_cs else ':' + str(cs_matches))
            cs_matches = 0

    for op, length in operations:
        if op == 0:
            for _ in range(length):
                if rpos in snps:
                    query.append('C')
                    append_cigar(8, 1)
                    flush_cs()
                    cs.append('*ac')
                    md.extend([str(md_matches), 'A'])
                    md_matches = 0
                else:
                    query.append('A')
                    append_cigar(7, 1)
                    cs_matches += 1
                    md_matches += 1
                rpos += 1
        elif op == 1:
            insert = ('GT' * length)[:length]
            query.append(insert)
            append_cigar(op, length)
            flush_cs()
            cs.append('+' + insert.lower())
        elif op == 2:
            append_cigar(op, length)
            flush_cs()
            cs.append('-' + 'a' * length)
            md.extend([str(md_matches), '^' + 'A' * length])
            md_matches = 0
            rpos += length
        elif op == 4:
            query.append('T' * length)
            append_cigar(op, length)
        else:
            raise AssertionError(f'Unsupported test operation: {op}')
    flush_cs()
    md.append(str(md_matches))
    return ''.join(query), extended, ''.join(md), ''.join(cs)


def parse_alignment(mode, operations, snps, haploid=False, qual=30):
    sequence, extended, md, cs = encode_alignment(operations, snps, mode == 'cs_long')
    header = pysam.AlignmentHeader.from_references(['chr1'], [1000])
    raw = pysam.AlignedSegment(header)
    raw.query_name = 'r1'
    raw.reference_id = 0
    raw.reference_start = 100
    raw.query_sequence = sequence
    raw.query_qualities = [qual] * len(sequence)
    raw.cigartuples = extended if mode in ('cigar_x', 'cigar_x_md') else operations
    if mode in ('md', 'cigar_x_md'):
        raw.set_tag('MD', md)
    if mode.startswith('cs_'):
        raw.set_tag('cs', cs)
    read = ExtendedRead.from_read(raw)
    read.index = 1
    key = 'chr1:160-170-A'
    read.loci = [(160, 170)]
    read.loci_coords = [(158, 172)]
    read.loci_keys = [key]
    read.left_flanks = [2]
    read.right_flanks = [2]
    read.loci_data = {key: ReadLocusInfo()}
    cooper = SimpleNamespace(
        haploid=haploid, args=SimpleNamespace(snp_qual=20, snp_dist=3000, snp_dist_max=0),
        cooper_snp_data={}, cooper_sorted_snps=SortedList(),
        cooper_read_data={1: ReadInfo(start=100, end=read.ref_end)},
        cooper_loci_keys=[key],
        cooper_loci_info={key: LocusInfo(chrom='chr1', start=160, end=170, motif='A')},
        prev_reads=set(), ref=SimpleNamespace(fetch=lambda chrom, start, end: 'A' * (end - start)),
    )
    (parse_cstag if mode.startswith('cs_') else parse_cigar)(cooper, read)
    return cooper, cooper.cooper_read_data[1]


@pytest.mark.parametrize('mode', MODES)
@pytest.mark.parametrize('name,operations,snps,expected,mask', CASES, ids=[case[0] for case in CASES])
def test_indel_masks_apply_before_and_after_indels(mode, name, operations, snps, expected, mask):
    cooper, read = parse_alignment(mode, operations, snps)
    assert {p for start, end in read.no_snps.intervals for p in range(start, end + 1)} == mask
    assert read.snps == expected
    assert set(cooper.cooper_snp_data) == expected
    assert list(cooper.cooper_sorted_snps) == sorted(expected)
    for position in expected:
        snp = cooper.cooper_snp_data[position]
        assert snp.sub == {'C': {1}}
        assert snp.cov == 1
        assert snp.qual == {1: 30}


@pytest.mark.parametrize('mode', MODES)
@pytest.mark.parametrize('qual,haploid', [(19, False), (30, True)])
def test_quality_and_haploid_filters_are_preserved(mode, qual, haploid):
    cooper, read = parse_alignment(mode, [(0, 20), (1, 2), (0, 60)], {116, 118, 124},
                                   haploid=haploid, qual=qual)
    assert read.snps == set()
    assert cooper.cooper_snp_data == {}


@pytest.mark.parametrize('mode', MODES)
@pytest.mark.parametrize('case', CASES[:2], ids=[case[0] for case in CASES[:2]])
def test_reference_support_excludes_masked_positions(mode, case):
    _, operations, _, allowed, mask = case
    cooper, read = parse_alignment(mode, operations, set())
    for position in mask | allowed:
        cooper.cooper_snp_data[position] = SNP(cov=1, sub={'C': {0}}, qual={0: 30})
        cooper.cooper_sorted_snps.add(position)
    for _ in range(2):
        record_ref_snps(cooper, {1}, 160, 170)
    assert read.ref_snps == allowed
    for position, snp in cooper.cooper_snp_data.items():
        assert snp.ref == ({1} if position in allowed else set())
        assert snp.cov == (2 if position in allowed else 1)


def test_mask_tracks_reference_skips_and_preserves_existing_exclusions():
    read = SimpleNamespace(ref_start=100, cigartuples=[(5, 4), (4, 5), (0, 10), (3, 20),
                                                     (1, 2), (0, 10), (9, 1), (0, 10)])
    data = ReadInfo(no_snps={150})
    assert mask_indel_snps(read, data).intervals == ((127, 133), (137, 143), (150, 150))


def test_mask_stops_at_reference_origin():
    read = SimpleNamespace(ref_start=0, cigartuples=[(0, 2), (2, 1), (0, 10)])
    assert mask_indel_snps(read, ReadInfo()).intervals == ((0, 6),)


def test_megabase_deletion_uses_one_interval():
    read = SimpleNamespace(ref_start=100, cigartuples=[(0, 10), (2, 1_000_000), (0, 10)])
    mask = mask_indel_snps(read, ReadInfo())
    assert mask.intervals == ((107, 1_000_113),)
    assert 106 not in mask and 107 in mask and 500_000 in mask
    assert 1_000_113 in mask and 1_000_114 not in mask


def test_mask_matches_its_definition_on_random_cigars():
    """The mask is built in one pass and relies on ranges coming in reference order; lookups need sorted bounds."""
    rng = random.Random(3)
    for _ in range(2000):
        start = rng.choice((0, 1, 2, 50))
        cigar = [(rng.choice((0, 0, 1, 1, 2, 2, 3, 4, 5, 7, 8, 9)), rng.choice((0, 1, 2, 3, 6, 7, 8, 30))) for _ in range(rng.randint(1, 25))]
        earlier = set(rng.sample(range(400), 5)) if rng.random() < 0.2 else set()

        expected, rpos = set(earlier), start
        for operation, length in cigar:
            if operation in (1, 9):
                expected.update(range(max(0, rpos - 3), rpos + 4))
            elif operation == 2:
                expected.update(range(max(0, rpos - 3), rpos + length + 4))
            if operation in (0, 2, 3, 7, 8):
                rpos += length

        data = ReadInfo(no_snps=set(earlier)) if earlier else ReadInfo()
        mask = mask_indel_snps(SimpleNamespace(ref_start=start, cigartuples=cigar), data)
        assert list(mask.bounds) == sorted(set(mask.bounds)), (start, cigar)
        assert {p for p in range(max(rpos, 400) + 10) if p in mask} == expected, (start, cigar)
