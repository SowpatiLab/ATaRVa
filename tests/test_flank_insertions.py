from types import SimpleNamespace

import pysam
import pytest

from ATARVA.locus_utils import process_flank_insertions


@pytest.mark.parametrize("is_left", [False, True])
@pytest.mark.parametrize("distance", [10, 11])
def test_flank_limit_and_outermost_insertion(tmp_path, is_left, distance):
    # Model a split expansion with the longer, farther fragment visited first.
    bed = tmp_path / "repeat.bed"
    bed.write_text("chr1\t11\t29\tGAA\n")
    indexed = pysam.tabix_index(str(bed), preset="bed")
    locus = SimpleNamespace(chrom="chr1", start=11, end=29, motif="GAA", motif_length=3)
    allele = "GAA" * 6
    if is_left:
        # The search window extends past the start of the contig.
        insertions = [(11 - distance, 0, 2040), (6, 2046, 2052)]
        expected = 0 if distance == 10 else 2046
    else:
        insertions = [(29 + distance, 12, 2052), (32, 0, 6)]
        expected = 2052 if distance == 10 else 6

    with pysam.TabixFile(indexed) as tbx:
        cooper = SimpleNamespace(
            args=SimpleNamespace(flank=10, debug_mode=False),
            tbx=tbx, ref=SimpleNamespace(fetch=lambda *_: allele),
        )
        boundary, accepted, *_ = process_flank_insertions(
            cooper, insertions, allele, len(allele), "GAA" * 684, locus, [], set(), is_left
        )
    assert boundary == expected
    assert accepted == {pos for pos, _, _ in insertions if 1 <= pos <= 39}
