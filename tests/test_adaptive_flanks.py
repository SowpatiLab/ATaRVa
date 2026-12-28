from types import SimpleNamespace

import pytest

from ATARVA import process_softclips as clips


def reference(sequence):
    return SimpleNamespace(fetch=lambda chrom, start, end: sequence[start:end])


@pytest.mark.parametrize("upstream", [True, False])
def test_retry_ambiguous_then_low_identity(monkeypatch, upstream):
    widths = []

    def align(args, case):
        widths.append(len(args.query))
        # A tie at the ambiguity threshold, then 29/40 exact matches,
        # then 30/40. M includes mismatches.
        second = 30 if len(args.query) == 60 else 10
        start = {60: 0, 120: 3, 250: 2}[len(args.query)]
        return 40, second, start, start + 39, 0, 39, "40M"

    monkeypatch.setattr(clips, "stripSW", align)
    hit = clips._align_flank(reference("A" * 600), "chr1", 300,
                             "A" * 32 + "C" * 11, 100, upstream=upstream)
    assert widths == [60, 120, 250]
    start = 50 if upstream else 300
    assert hit == (start, start + 39, 102, 141, 40)


def test_missing_secondary_score_checks_disjoint_hits(monkeypatch):
    def align(args, case):
        return 60, 0, 0, 29, 0, 29, "30M"

    monkeypatch.setattr(clips, "stripSW", align)
    assert clips._align_flank(reference("A" * 250), "chr1", 0,
                              "A" * 60, 0, upstream=False) is None


def test_short_contig_exact_minimum():
    seq = "ACTGGTCAACATCGATGTCGACTGTACCGA"
    assert clips._align_flank(reference(seq), "chr1", 30, seq, 5,
                              upstream=True) == (0, 29, 5, 34, 60)


def test_extended_flank_preserves_insertion_at_anchor():
    cooper = SimpleNamespace(ref=reference("A" * 100))
    read = SimpleNamespace(query_sequence="A" * 300, chrom="chr1")
    result = clips.align_flank_stretch(cooper, read, (0, 100, 0, 300),
                                       "downstream", anchor=(0, 200))
    assert result["cigar"] == "200I100="


@pytest.mark.parametrize("width, required", [(60, 32), (120, 30), (250, 28), (500, 28)])
@pytest.mark.parametrize("below", [False, True])
def test_window_identity_threshold_and_cap(monkeypatch, width, required, below):
    attempts = []

    def align(args, case):
        attempts.append(len(args.query))
        second = 10 if len(args.query) == width else 30
        return 40, second, 0, 39, 0, 39, "40M"

    monkeypatch.setattr(clips, "stripSW", align)
    matches = required - int(below)
    clip = "A" * matches + "C" * (40 - matches)
    hit = clips._align_flank(reference("A" * 1000), "chr1", 0, clip, 0, upstream=False)
    assert (hit is None) == below
    assert attempts[-1] == (500 if below else width)
