"""Check actual debug-log names and locus entries through the genotyping CLI."""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from test_haplotag import build_inputs, make_read, phased_reads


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
        with pysam.VariantFile(str(tmp_path / name.replace("_debug.log", ".vcf"))) as vcf:
            for record in vcf:
                assert record.samples[0]["RAL"] == ("6", ".", ".")
                assert record.samples[0]["RAF"] == ("12", ".", ".")


def test_no_debug_log_without_debug_mode(tmp_path, debug_inputs):
    fasta, regions, bam = debug_inputs
    run_genotype(tmp_path, fasta, regions, [bam], ["-o", "custom.vcf"])
    assert not list(tmp_path.rglob("*.log"))
    with pysam.VariantFile(str(tmp_path / "custom.vcf")) as vcf:
        histogram_fields = {"RAL", "RAF"}
        assert histogram_fields.isdisjoint(vcf.header.formats)
        assert all(histogram_fields.isdisjoint(record.format) for record in vcf)


def test_debug_allele_histograms_use_haplogroup_membership(tmp_path):
    reads = phased_reads(9, 10)
    reads += [
        make_read("hp1_reference_length", 20, expanded=False, hp=1, ps=500),
        make_read("untagged_reference_length", 21, expanded=False),
        make_read("untagged_expanded_length", 22, expanded=True),
    ]
    fasta, regions, bam = build_inputs(tmp_path, reads)
    run_genotype(tmp_path, fasta, str(regions), [bam], [
        "--debug", "--haplotag", "HP", "--flank", "10", "-o", "histograms.vcf",
    ])

    with pysam.VariantFile(str(tmp_path / "histograms.vcf")) as vcf:
        for key in ("RAL", "RAF"):
            assert vcf.header.formats[key].number == 3
            assert vcf.header.formats[key].type == "String"
        record, = vcf
        assert record.samples[0]["RAL"] == ("30-42", "30", "30-42")
        assert record.samples[0]["RAF"] == ("1-9", "10", "1-1")


def test_debug_allele_histograms_for_failed_calls(tmp_path, debug_inputs):
    fasta, _, bam = debug_inputs
    bed = tmp_path / "failed_loci.bed"
    bed.write_text("chrT\t100\t106\tCAG\t3\nchrT\t1000\t1006\tCAG\t3\n")
    regions = pysam.tabix_index(str(bed), preset="bed", force=True)
    run_genotype(tmp_path, fasta, regions, [bam], [
        "--debug", "--gvcf", "--min-reads", "20", "-o", "failed.vcf",
    ])

    with pysam.VariantFile(str(tmp_path / "failed.vcf")) as vcf:
        uncovered, low_depth = vcf
        assert "FAIL" in uncovered.filter
        assert uncovered.samples[0]["RAL"] == (".",)
        assert uncovered.samples[0]["RAF"] == (".",)
        assert "LESS_READS" in low_depth.filter
        assert low_depth.samples[0]["RAL"] == (".", ".", "6")
        assert low_depth.samples[0]["RAF"] == (".", ".", "12")
