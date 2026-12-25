"""ExtendedRead keeps the sequence and qualities as Python attributes instead of encoding them into a second BAM record."""
import random
from array import array
from types import SimpleNamespace

import pysam

from ATARVA.sa_utils import SupplementaryAlignment, process_upstreamsa
from ATARVA.structures import ExtendedRead

rng = random.Random(1)
REF = "".join(rng.choice("ACGT") for _ in range(500))
QUERY = REF[:200] + REF[300:]       # 100 bp deletion between two alignments of the same read


def make_read(start, cigar, sequence, tags=()):
    raw = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 1000}]}))
    raw.query_name = "read1"
    raw.query_sequence = sequence
    raw.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
    raw.flag = 16
    raw.reference_id = 0
    raw.reference_start = start
    raw.mapping_quality = 60
    raw.cigarstring = cigar
    for tag, value in tags:
        raw.set_tag(tag, value)
    return raw


def test_copy_has_the_same_values_as_the_original_read():
    raw = make_read(10, "5S100M2D50M3I40M2S", QUERY[:200], [("MD", "100^AC90"), ("HP", 1), ("PS", 7)])
    read = ExtendedRead.from_read(raw)

    for name in ("query_name", "query_sequence", "query_qualities", "flag", "is_forward", "reference_start", "reference_end",
                 "mapping_quality", "cigarstring", "cigartuples", "tags"):
        assert getattr(read, name) == getattr(raw, name), name
    assert (read.query_start, read.query_end) == (raw.query_alignment_start, raw.query_alignment_end)
    assert read.mean_qual == 40
    assert read.query_source is raw


def test_copy_does_not_encode_the_sequence_again():
    read = ExtendedRead.from_read(make_read(0, "200M", QUERY[:200]))

    assert read.query_sequence == QUERY[:200]
    assert pysam.AlignedSegment.query_sequence.__get__(read) is None


def test_reads_do_not_share_sequences():
    first = ExtendedRead.from_read(make_read(0, "200M", QUERY[:200]))
    second = ExtendedRead.from_read(make_read(0, "200M", QUERY[200:]))

    assert (first.query_sequence, second.query_sequence) == (QUERY[:200], QUERY[200:])


def test_supplementary_alignment_supplies_the_full_sequence():
    upstream = make_read(0, "200M200S", QUERY)
    upstream.query_qualities = array("B", [30] * 400)
    clipped = make_read(300, "200H200M", QUERY[200:])
    read = ExtendedRead.from_read(clipped)
    sa_read = SupplementaryAlignment.from_read(upstream, upstream.cigartuples, upstream)
    ref = SimpleNamespace(fetch=lambda chrom, start, end: REF[start:end])

    assert process_upstreamsa(SimpleNamespace(chrom="chr1"), ref, read, sa_read, 180, 320)
    assert read.query_sequence == QUERY
    assert list(read.query_qualities) == [30] * 400
    assert read.query_source is upstream
    assert sum(length for op, length in read.cigartuples if op in (0, 1, 4, 7, 8)) == 400
    assert clipped.query_sequence == QUERY[200:]        # the original record is untouched
