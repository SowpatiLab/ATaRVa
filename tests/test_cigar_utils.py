"""Regression coverage for SNP extraction from extended CIGAR operations."""
from types import SimpleNamespace

import pysam
import pytest
from sortedcontainers import SortedList

from ATARVA.cigar_utils import parse_cigar
from ATARVA.sa_utils import SupplementaryAlignment, process_upstreamsa
from ATARVA.structures import ExtendedRead, LocusInfo, ReadInfo, ReadLocusInfo


LOCUS_KEY = "chr1:120-130-A"


def make_cooper(haploid=False):
    return SimpleNamespace(
        haploid=haploid,
        args=SimpleNamespace(snp_qual=20),
        cooper_snp_data={},
        cooper_sorted_snps=SortedList(),
        cooper_read_data={},
        cooper_loci_keys=[LOCUS_KEY],
        cooper_loci_info={LOCUS_KEY: LocusInfo(chrom="chr1", start=120, end=130, motif="A")},
        prev_reads=set(),
        ref=SimpleNamespace(fetch=lambda chrom, start, end: "A" * (end - start)),
    )


def test_supplementary_cache_preserves_geometry_and_query_source():
    header = pysam.AlignmentHeader.from_references(["chr1"], [1000])
    full_query = "CG" * 50
    upstream = pysam.AlignedSegment.fromstring(
        f"read1\t0\tchr1\t101\t60\t50M50S\t*\t0\t0\t{full_query}\t{'?' * 100}\tMM:Z:C+m,0;\tML:B:C,240",
        header,
    )
    downstream = pysam.AlignedSegment.fromstring(
        f"read1\t2048\tchr1\t151\t60\t50H50M\t*\t0\t0\t{full_query[50:]}\t{'?' * 50}",
        header,
    )
    cached = SupplementaryAlignment.from_read(upstream, upstream.cigartuples, upstream)
    hard_clipped = SupplementaryAlignment.from_read(downstream, downstream.cigartuples, downstream)
    assert cached.query_source is upstream
    assert hard_clipped.query_source is None
    assert hard_clipped.cigartuples == downstream.cigartuples

    read = ExtendedRead.from_read(downstream)
    cooper = SimpleNamespace(chrom="chr1")
    reference = SimpleNamespace(fetch=lambda chrom, start, end: full_query[start - 100:end - 100])
    assert process_upstreamsa(cooper, reference, read, cached, 140, 160)
    assert read.query_sequence == full_query
    assert read.query_source is upstream
    assert read.query_source.modified_bases == {("C", 0, "m"): [(0, 240)]}

    stitched = SupplementaryAlignment.from_read(read, read.cigartuples, read.query_source)
    assert stitched.cigartuples == [(4, 40), (0, 60)]
    assert stitched.query_source is upstream


def parse_read(cooper, cigar, sequence, qualities=None, index=1, md=None):
    header = pysam.AlignmentHeader.from_references(["chr1"], [1000])
    raw = pysam.AlignedSegment(header)
    raw.query_name = f"read{index}"
    raw.reference_id = 0
    raw.reference_start = 100
    raw.query_sequence = sequence
    raw.query_qualities = qualities if qualities is not None else [30] * len(sequence)
    raw.cigarstring = cigar
    if md is not None:
        raw.set_tag("MD", md)
    read = ExtendedRead.from_read(raw)
    read.index = index
    read.loci = [(120, 130)]
    read.loci_coords = [(118, 132)]
    read.loci_keys = [LOCUS_KEY]
    read.left_flanks = [2]
    read.right_flanks = [2]
    read.loci_data = {LOCUS_KEY: ReadLocusInfo()}
    cooper.cooper_read_data[index] = ReadInfo(start=100, end=read.ref_end)
    parse_cigar(cooper, read)
    return read


@pytest.mark.parametrize("cigar, sequence, expected", [
    ("5=3X27=", "A" * 5 + "CGT" + "A" * 27, {105: "C", 106: "G", 107: "T"}),
    ("5=1X29=", "A" * 5 + "C" + "A" * 29, {105: "C"}),
    ("18=15X2=", "A" * 18 + "CGT" * 5 + "AA", {118: "C", 119: "G", 131: "G", 132: "T"}),
    # In both cases the first two mismatches fall inside the indel mask.
    ("2S3=2I2=3X27=", "TTAAAGGAACGT" + "A" * 27, {107: "T"}),
    ("2S3=2D2=3X27=", "TTAAAAACGT" + "A" * 27, {109: "T"}),
])
def test_x_operations_record_every_eligible_base(cigar, sequence, expected):
    cooper = make_cooper()
    read = parse_read(cooper, cigar, sequence)
    assert cooper.cooper_read_data[1].snps == set(expected)
    assert list(cooper.cooper_sorted_snps) == sorted(expected)
    assert set(cooper.cooper_snp_data) == set(expected)
    for pos, base in expected.items():
        snp = cooper.cooper_snp_data[pos]
        assert snp.cov == 1
        assert snp.sub == {base: {1}}
        assert snp.qual == {1: 30}

    # Grouping adjacent mismatches into one CIGAR operation must not change the result.
    split_cooper = make_cooper()
    split_cigar = cigar.replace("15X", "1X" * 15).replace("3X", "1X" * 3)
    split_read = parse_read(split_cooper, split_cigar, sequence)
    assert cooper.cooper_snp_data == split_cooper.cooper_snp_data
    assert read.loci_data == split_read.loci_data


def test_x_operation_filters_each_base_quality():
    cooper = make_cooper()
    parse_read(cooper, "5=3X27=", "A" * 5 + "CGT" + "A" * 27,
               qualities=[30] * 5 + [10, 20, 40] + [30] * 27)
    assert cooper.cooper_read_data[1].snps == {106, 107}
    assert cooper.cooper_snp_data[106].qual == {1: 20}
    assert cooper.cooper_snp_data[107].qual == {1: 40}


def test_x_operation_updates_support_from_multiple_reads():
    cooper = make_cooper()
    parse_read(cooper, "5=3X27=", "A" * 5 + "CGT" + "A" * 27, index=1)
    parse_read(cooper, "5=3X27=", "A" * 5 + "CCT" + "A" * 27, index=2)
    assert list(cooper.cooper_sorted_snps) == [105, 106, 107]
    assert all(snp.cov == 2 for snp in cooper.cooper_snp_data.values())
    assert cooper.cooper_snp_data[105].sub == {"C": {1, 2}}
    assert cooper.cooper_snp_data[106].sub == {"G": {1}, "C": {2}}
    assert cooper.cooper_snp_data[107].sub == {"T": {1, 2}}


def test_x_operation_does_not_double_count_md_mismatches():
    cooper = make_cooper()
    parse_read(cooper, "5=3X27=", "A" * 5 + "CGT" + "A" * 27, md="5A0A0A27")
    assert set(cooper.cooper_snp_data) == {105, 106, 107}
    assert all(snp.cov == 1 for snp in cooper.cooper_snp_data.values())


def test_x_operation_skips_snp_collection_for_haploid_reads():
    cooper = make_cooper(haploid=True)
    parse_read(cooper, "5=3X27=", "A" * 5 + "CGT" + "A" * 27)
    assert not cooper.cooper_snp_data
    assert not cooper.cooper_read_data[1].snps
