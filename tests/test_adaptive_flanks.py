from types import SimpleNamespace

import pytest

from ATARVA import process_softclips as clips


def reference(sequence):
    return SimpleNamespace(fetch=lambda chrom, start, end: sequence[start:end])


@pytest.mark.parametrize("upstream", [True, False])
def test_retry_ambiguous_then_low_identity(monkeypatch, upstream):
    widths = []

    def align(args, case):
        if len(args.target) == 30:
            return 30, 0, 0, 29, 0, 29, "30M"
        widths.append(len(args.query))
        # A tie at the ambiguity threshold, then 29/40 exact matches,
        # then 30/40. M includes mismatches.
        second = 30 if len(args.query) == 60 else 10
        start = {60: 0, 120: 3, 250: 2}[len(args.query)]
        return 40, second, start, start + 39, 0, 39, "40M"

    monkeypatch.setattr(clips, "stripSW", align)
    hit = clips._align_flank(reference("A" * 600), "chr1", 300,
                             "A" * 32 + "C" * 11 + "A" * 27, 100, upstream=upstream)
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
        score = 40 if len(args.query) == width else 0
        return score, 10, 0, 39, 0, 39, "40M"

    monkeypatch.setattr(clips, "stripSW", align)
    matches = required - int(below)
    clip = "A" * matches + "C" * (40 - matches)
    hit = clips._align_flank(reference("A" * 1000), "chr1", 0, clip, 0, upstream=False)
    assert (hit is None) == below
    assert attempts[-1] == (500 if below else width)


@pytest.mark.parametrize("competitor", ["left", "right", None])
def test_overlapping_secondary_requires_a_separate_hit(monkeypatch, competitor):
    left, right = "C" * 50, "G" * 50
    clip = left + "A" * 60 + right
    seen = []

    def align(args, case):
        if args.target == clip:
            # A perfect 60 bp hit with a masked secondary score of 91/120.
            return 120, 91, 50, 109, 0, 59, "60M"
        assert args.target in (left, right)
        side = "left" if args.target == left else "right"
        seen.append(side)
        return (90 if side == competitor else 27), 0, 0, 49, 0, 49, "50M"

    monkeypatch.setattr(clips, "stripSW", align)
    result = clips._align_flank(reference("A" * 500), "chr1", 0, clip, 7, upstream=False)
    if competitor:
        assert result is None
        assert competitor in seen
    else:
        assert result == (0, 59, 57, 116, 120)
        assert seen == ["left", "right"]
