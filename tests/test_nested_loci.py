"""Region bounds must cover outer loci even when the final catalog row is nested."""
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest

from ATARVA.baseline import Cooper
from ATARVA.genotype import splitregions_density
from test_haplotag import MOTIF, REPEAT_END, REPEAT_START, build_inputs, make_read


@pytest.mark.parametrize("coords, threads", [
    ([(100, 1000), (200, 300)], 1),
    ([(100, 1000), (200, 300), (200000, 201000), (200100, 200200)], 1),
    ([(100, 1000), (200, 300), (2000, 2100), (3000, 3100)], 2),
    ([(100, 1000), (200, 300), (200, 400)], 1),
])
def test_nested_region_bounds_and_catalog_iteration(tmp_path, coords, threads):
    bed = tmp_path / "loci.bed"
    bed.write_text("".join(f"chr1\t{start}\t{end}\tAC\n" for start, end in coords))
    indexed = pysam.tabix_index(str(bed), preset="bed", force=True)

    with pysam.TabixFile(indexed) as tbx:
        chunks = splitregions_density(tbx, ["chr1"], len(coords), threads, 1000, 10)
        catalog_reader = SimpleNamespace(_tbx=tbx)
        observed = []
        for chunk in chunks:
            for chrom, first, last in chunk:
                assigned = [(start, end) for start, end in coords if first[0] <= start <= last[0]]
                assert last[1] == max(end for _, end in assigned)
                observed.extend(Cooper.read_catalog(
                    catalog_reader, chrom, first[0], last[1], first, last
                ))

    assert observed == [f"chr1:{start}-{end}-AC" for start, end in coords]


@pytest.mark.parametrize("threads", [1, 4])
def test_nested_loci_are_both_genotyped(tmp_path, threads):
    reads = [make_read(f"r{i}", 500 + i, expanded=False) for i in range(12)]
    fa, _, bam = build_inputs(tmp_path, reads)
    coords = [(REPEAT_START, REPEAT_END)] + [
        (REPEAT_START + offset, REPEAT_START + offset + 12) for offset in (3, 6, 9)
    ]
    bed = tmp_path / "nested.bed"
    bed.write_text("".join(f"chrT\t{start}\t{end}\t{MOTIF}\t3\n" for start, end in coords))
    indexed = pysam.tabix_index(str(bed), preset="bed", force=True)
    out = tmp_path / "out.vcf"
    result = subprocess.run(
        [sys.executable, "-m", "ATARVA.core", "genotype", "-f", str(fa),
         "-b", str(bam), "-r", indexed, "-o", str(out), "-t", str(threads)],
        cwd=Path(__file__).resolve().parent.parent,
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    with pysam.VariantFile(str(out)) as vcf:
        records = list(vcf)
    assert [(r.info["START"], r.stop) for r in records] == coords
    assert all("PASS" in r.filter for r in records)
