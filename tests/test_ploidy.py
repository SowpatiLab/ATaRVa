from types import SimpleNamespace

import pytest

from ATARVA.genotype import genotype_run, parse_karyotypes
from ATARVA.genotype_utils import contig_ploidy


@pytest.mark.parametrize("names,xx,xy", [
    (["X", "x", "chrX", "CHRx", "X_alt", "chrx_random"], 2, 1),
    (["Y", "y", "chrY", "chry", "Y_alt", "ChrY_random"], 0, 1),
    (["chr1", "chrXY", "chrY2", "Xfoo", "chrUn_Y"], 2, 2),
])
def test_contig_ploidy(names, xx, xy):
    for name in names:
        assert contig_ploidy(name, False) == xx
        assert contig_ploidy(name, True) == xy


def test_karyotype_defaults_and_order():
    assert parse_karyotypes(None, 2) == [False, False]
    assert parse_karyotypes(["xy", "XX", "Xy"], 3) == [True, False, True]


@pytest.mark.parametrize("labels,message", [
    (["XX", "XXY"], "invalid --karyotype 'XXY' for sample 2"),
    (["X0", "XY"], "invalid --karyotype 'X0' for sample 1"),
    (["XY"], "expected 2, received 1"),
    (["XY", "XX", "XY"], "expected 2, received 3"),
])
def test_reject_invalid_karyotypes_before_file_access(labels, message):
    args = SimpleNamespace(bam=["one.bam", "two.bam"], karyotype=labels)
    with pytest.raises(SystemExit, match=message):
        genotype_run(args)
