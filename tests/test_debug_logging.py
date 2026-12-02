"""Check actual debug-log names and locus entries through the genotyping CLI."""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from test_haplotag import build_inputs, make_read


ROOT = Path(__file__).resolve().parent.parent
EXPECTED_LINES = {
    f"DEBUG - chrT:{start}-{end}-CAG;Larger_ins=0;Partial_ins=0;Complete_ins=0"
    for start, end in [(1000, 1006), (1024, 1030)]
}


@pytest.fixture
def debug_inputs(tmp_path):
    reads = [make_read(f"r{i}", 500 + i, expanded=False) for i in range(12)]
    fasta, _, bam = build_inputs(tmp_path, reads)
    bed = tmp_path / "debug_loci.bed"
    bed.write_text("chrT\t1000\t1006\tCAG\t3\nchrT\t1024\t1030\tCAG\t3\n")
    regions = pysam.tabix_index(str(bed), preset="bed", force=True)
    return fasta, regions, bam


def run_genotype(tmp_path, fasta, regions, bams, extra):
    result = subprocess.run(
        [sys.executable, "-m", "ATARVA.core", "genotype", "-f", str(fasta),
         "-r", regions, "-b", *map(str, bams), "--flank", "0", *extra],
        cwd=tmp_path,
        env=dict(os.environ, PYTHONPATH=os.pathsep.join([str(ROOT), os.environ.get("PYTHONPATH", "")])),
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("multiple, threads, output, expected", [
    (False, 1, None, ["reads_debug.log"]),
    (False, 1, "custom.vcf", ["custom_debug.log"]),
    (False, 2, "custom.vcf", ["custom_debug.log"]),
    (False, 1, "results/", ["results/reads_debug.log"]),
    (True, 1, "cohort.vcf", ["cohort/first_debug.log", "cohort/second_debug.log"]),
    (True, 2, "cohort.vcf", ["cohort/first_debug.log", "cohort/second_debug.log"]),
])
def test_debug_log_names_and_contents(tmp_path, debug_inputs, multiple, threads, output, expected):
    fasta, regions, bam = debug_inputs
    bams = [bam]
    if multiple:
        bams = []
        for name in ("first", "second"):
            sample = tmp_path / f"{name}.bam"
            shutil.copyfile(bam, sample)
            shutil.copyfile(str(bam) + ".bai", str(sample) + ".bai")
            bams.append(sample)

    # A new run should replace entries from an earlier run with the same output name.
    for name in expected:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("stale log entry\n")

    extra = ["--debug-mode", "--threads", str(threads)]
    if output is not None:
        extra += ["-o", output]
    run_genotype(tmp_path, fasta, regions, bams, extra)

    assert {str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*debug*.log")} == set(expected)
    for name in expected:
        lines = (tmp_path / name).read_text().splitlines()
        assert len(lines) == len(EXPECTED_LINES)
        assert set(lines) == EXPECTED_LINES


def test_no_debug_log_without_debug_mode(tmp_path, debug_inputs):
    fasta, regions, bam = debug_inputs
    run_genotype(tmp_path, fasta, regions, [bam], ["-o", "custom.vcf"])
    assert not list(tmp_path.rglob("*.log"))
