"""Check actual debug-log names and locus entries through the genotyping CLI."""
import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from ATARVA import baseline, consensus, core, genotype
from test_haplotag import build_inputs, make_read, phased_reads


ROOT = Path(__file__).resolve().parent.parent
EXPECTED_LOCI = {
    f"--- Locus chrT:{start}-{end}-CAG ---"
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


def read_log(path):
    with gzip.open(path, 'rt', encoding='utf-8') as log:
        return log.read()


@pytest.mark.parametrize("multiple, threads, output, expected", [
    (False, 1, None, ["reads_debug.log.gz"]),
    (False, 1, "custom.vcf", ["custom_debug.log.gz"]),
    (False, 2, "custom.vcf", ["custom_debug.log.gz"]),
    (False, 1, "results/", ["results/reads_debug.log.gz"]),
    (True, 1, "cohort.vcf", ["cohort/first_debug.log.gz", "cohort/second_debug.log.gz"]),
    (True, 2, "cohort.vcf", ["cohort/first_debug.log.gz", "cohort/second_debug.log.gz"]),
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
        with gzip.open(path, "wt") as log:
            log.write("stale log entry\n")

    extra = ["--debug-mode", "--threads", str(threads)]
    if output is not None:
        extra += ["-o", output]
    run_genotype(tmp_path, fasta, regions, bams, extra)

    assert {str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*debug*.log*")} == set(expected)
    for name in expected:
        text = read_log(tmp_path / name)
        assert "stale log entry" not in text
        lines = text.splitlines()
        loci = [line for line in lines if line.startswith("--- Locus")]
        assert len(loci) == len(EXPECTED_LOCI)
        assert set(loci) == EXPECTED_LOCI
        assert text.count("[Flank insertions]\n    Larger insertions 0 | Partial 0 | Complete 0") == 2
        assert text.count("[Read support]\n    Aligned overlaps after mapping and window filters 12") == 2
        assert text.count("=== Skipped soft-clip processing ===\nNone.") == 1
        assert text.count("=== Sample summary for ") == 1
        assert "Loci in catalog selection 2 | Attempted 2 | Called 2 | Skipped 0" in text
        with pysam.VariantFile(str(tmp_path / name.replace("_debug.log.gz", ".vcf"))) as vcf:
            for record in vcf:
                assert record.samples[0]["RAL"] == ("6", ".", ".")
                assert record.samples[0]["RAF"] == ("12", ".", ".")


def test_no_debug_log_without_debug_mode(tmp_path, debug_inputs):
    fasta, regions, bam = debug_inputs
    run_genotype(tmp_path, fasta, regions, [bam], ["-o", "custom.vcf"])
    assert not list(tmp_path.rglob("*debug*.log*"))
    with pysam.VariantFile(str(tmp_path / "custom.vcf")) as vcf:
        histogram_fields = {"RAL", "RAF"}
        assert histogram_fields.isdisjoint(vcf.header.formats)
        assert all(histogram_fields.isdisjoint(record.format) for record in vcf)


def test_insufficient_poa_budget_before_file_checks(monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr(genotype.psutil, "virtual_memory", lambda: SimpleNamespace(available=12_500_000_000))
    monkeypatch.setattr(sys, "argv", [
        "atarva", "genotype", "-f", "missing.fa", "-r", "missing.bed.gz", "-b", "missing.bam",
        "--threads", "8", "--mem", "4.839999999", "-o", "unused.vcf",
    ])
    with pytest.raises(SystemExit) as error:
        core.main()
    message = str(error.value)
    assert "POA budget must be at least 1 GB" in message
    assert "at least 4.84 GB" in message
    assert "Available RAM on this machine: 12.50 GB" in message


@pytest.mark.parametrize("mem_args", [[], ["--mem", "0.4802"]])
def test_poa_subset_logs_locus(tmp_path, monkeypatch, mem_args):
    # Allow tiny synthetic alignments to exercise POA selection at byte boundaries.
    monkeypatch.setattr(genotype, "MIN_POA_BYTES", 1)
    fasta, regions, bam = build_inputs(tmp_path, phased_reads(10, 10))
    if not mem_args:
        monkeypatch.setattr(consensus, "POA_SKIP_BYTES", 200_000)
    monkeypatch.setattr(sys, "argv", [
        "atarva", "genotype", "-f", str(fasta), "-r", str(regions), "-b", str(bam),
        "--haplotag", "HP", "--debug-mode", "-o", str(tmp_path / "skip.vcf"), *mem_args,
    ])
    core.main()

    lines = read_log(tmp_path / "skip_debug.log.gz").splitlines()
    assert [line for line in lines if "used subset POA" in line] == [
        "    H1 used subset POA with 5 of 10 reads remaining after outlier filtering "
        "(lengths 42-42 bp, estimated DP memory 0.000176 GB). "
        "Full abPOA would need an estimated 0.000353 GB (POA budget 0.0002 GB)."
    ]
    assert "--- Locus chrT:1000-1030-CAG ---" in lines
    assert "  [Consensus]" in lines


@pytest.mark.parametrize("limit,expected", [
    (None, "used full POA with 10 reads"),
    ("0.4803528", "used full POA with 10 reads"),
    ("0.480352799", "used subset POA with 9 of 10 reads"),
    ("0.48007056", "used subset POA with 2 of 10 reads"),
    ("0.480070559", "skipped POA"),
    ("0.480035279", "skipped POA"),
], ids=['default', 'full-exact', 'full-minus-byte', 'pair-exact', 'pair-minus-byte', 'seed-minus-byte'])
def test_poa_consensus_at_cli_memory_boundaries(tmp_path, monkeypatch, limit, expected):
    # Allow tiny synthetic alignments to exercise POA selection at byte boundaries.
    monkeypatch.setattr(genotype, "MIN_POA_BYTES", 1)
    fasta, regions, bam = build_inputs(tmp_path, phased_reads(10, 10))
    # Ten 42 bp reads cost 352,800 bytes and two cost 70,560 bytes above the 480 MB worker allowance.
    output = tmp_path / "consensus.vcf"
    argv = ["atarva", "genotype", "-f", str(fasta), "-r", str(regions), "-b", str(bam),
            "--haplotag", "HP", "--debug-mode", "-o", str(output)]
    if limit is not None:
        argv.extend(["--mem", limit])
    monkeypatch.setattr(sys, "argv", argv)
    core.main()

    log = read_log(tmp_path / "consensus_debug.log.gz")
    assert f"    H1 {expected}" in log
    if expected == "skipped POA":
        assert (
            "H1 skipped POA. Full abPOA would need an estimated 0.000353 GB for all 10 reads "
            "after outlier filtering (POA budget "
        ) in log
    with pysam.VariantFile(str(output)) as vcf:
        record, = vcf
        assert sorted(record.samples[0]["AL"]) == [30, 42]


def test_parallel_poa_with_fixed_budget_has_repeatable_output(tmp_path, debug_inputs, monkeypatch):
    fasta, regions, bam = debug_inputs
    # Exactly 1 GB remains after two worker allowances.
    args = ["--threads", "2", "--mem", "1.96", "--debug-mode", "-o", "fixed.vcf"]
    outputs = []
    for seed in ("1", "2"):
        monkeypatch.setenv("PYTHONHASHSEED", seed)
        run_genotype(tmp_path, fasta, regions, [bam], args)
        vcf = (tmp_path / "fixed.vcf").read_bytes()
        log = read_log(tmp_path / "fixed_debug.log.gz")
        assert log.count("used full POA with 12 reads") == 2
        outputs.append((vcf, log))
    assert outputs[0] == outputs[1]


def test_oversized_softclip_logs_candidates_outside_processing_window(tmp_path, monkeypatch):
    reads = []
    for clip_length in (29_999, 30_000, 30_001):
        read = make_read(f"clip_{clip_length}", 1012, expanded=False)
        read.query_sequence = "A" * clip_length + read.query_sequence
        read.cigartuples = [(4, clip_length), *read.cigartuples]
        read.query_qualities = pysam.qualitystring_to_array("?" * read.query_length)
        reads.append(read)
    right_clip = make_read("right_clip", 1013, expanded=False)
    right_clip.query_sequence = right_clip.query_sequence[:7] + "A" * 30_000
    right_clip.cigartuples = [(0, 7), (4, 30_000)]
    right_clip.query_qualities = pysam.qualitystring_to_array("?" * right_clip.query_length)
    right_clip.set_tag("MD", "7")
    reads.append(right_clip)
    fasta, _, bam = build_inputs(tmp_path, reads)
    bed = tmp_path / "softclip_loci.bed"
    bed.write_text("chrT\t1000\t1006\tCAG\t3\nchrT\t1006\t1012\tCAG\t3\nchrT\t1024\t1030\tCAG\t3\n")
    regions = pysam.tabix_index(str(bed), preset="bed", force=True)
    parsed_loci = {}
    parse_cigar = baseline.parse_cigar

    def capture_loci(cooper, read):
        parsed_loci[read.query_name] = read.loci
        return parse_cigar(cooper, read)

    monkeypatch.setattr(baseline, "parse_cigar", capture_loci)
    monkeypatch.setattr(sys, "argv", [
        "atarva", "genotype", "-f", str(fasta), "-r", regions, "-b", str(bam),
        "--flank", "0", "--debug-mode", "--use-softclip", "-o", str(tmp_path / "softclip.vcf"),
    ])
    core.main()

    assert parsed_loci["clip_29999"] == [(1000, 1006), (1006, 1012), (1024, 1030)]
    assert parsed_loci["clip_30000"] == parsed_loci["clip_30001"] == [(1024, 1030)]
    assert "right_clip" not in parsed_loci

    text = read_log(tmp_path / "softclip_debug.log.gz")
    locus_blocks, softclips = text.split("=== Skipped soft-clip processing ===\n")
    lines = softclips.split("=== Sample summary")[0].splitlines()
    assert "Skipped soft-clip processing for read" not in locus_blocks
    assert "[Flank rescue]" in locus_blocks
    assert "Soft-clip skip entries 3" in text
    assert [line for line in lines if "Skipped soft-clip processing" in line] == [
        f"Skipped soft-clip processing for read clip_{length} "
        f"(left clip {length} bp, right clip 0 bp, cutoff 30000 bp). "
        "Potentially affected loci chrT:1000-1006-CAG, chrT:1006-1012-CAG"
        for length in (30_000, 30_001)
    ] + [
        "Skipped soft-clip processing for read right_clip (left clip 0 bp, right clip 30000 bp, cutoff 30000 bp). "
        "Potentially affected loci chrT:1024-1030-CAG"
    ]


def test_skipped_locus_without_vcf_record_is_logged_once(tmp_path, monkeypatch):
    fasta, regions, bam = build_inputs(tmp_path, phased_reads(10, 10))

    def fail_haplogroup(cooper, locus_key):
        cooper.cooper_loci_data[locus_key].skip_code = 1

    monkeypatch.setattr(baseline, "analyse_genotype", fail_haplogroup)
    monkeypatch.setattr(sys, "argv", [
        "atarva", "genotype", "-f", str(fasta), "-r", str(regions), "-b", str(bam),
        "--debug-mode", "-o", str(tmp_path / "skipped.vcf"),
    ])
    core.main()

    lines = read_log(tmp_path / "skipped_debug.log.gz").splitlines()
    skipped, = [line for line in lines if "Skipped locus" in line]
    assert skipped.startswith("    Skipped locus. Insufficient read support for a haplogroup")
    assert "Loci in catalog selection 1 | Attempted 1 | Called 0 | Skipped 1" in lines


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

    lines = read_log(tmp_path / "histograms_debug.log.gz").splitlines()
    assert "    Method read haplotags" in lines
    assert "    Called. Supporting reads by allele group 10, 10" in lines
    assert [line for line in lines if "consensus length outliers" in line] == [
        "    H1 removed 1 of 10 reads as consensus length outliers. "
        "Removed reads hp1_reference_length (30 bp)"
    ]

    with pysam.VariantFile(str(tmp_path / "histograms.vcf")) as vcf:
        for key in ("RAL", "RAF"):
            assert vcf.header.formats[key].number == 3
            assert vcf.header.formats[key].type == "String"
        record, = vcf
        assert record.samples[0]["RAL"] == ("30-42", "30", "30-42")
        assert record.samples[0]["RAF"] == ("1-9", "10", "1-1")


@pytest.mark.parametrize("gvcf", [False, True])
def test_debug_allele_histograms_for_failed_calls(tmp_path, debug_inputs, gvcf):
    fasta, _, bam = debug_inputs
    bed = tmp_path / "failed_loci.bed"
    bed.write_text("chrT\t100\t106\tCAG\t3\nchrT\t1000\t1006\tCAG\t3\n")
    regions = pysam.tabix_index(str(bed), preset="bed", force=True)
    options = ["--debug", "--min-reads", "20", "-o", "failed.vcf"]
    if gvcf:
        options.append("--gvcf")
    run_genotype(tmp_path, fasta, regions, [bam], options)

    lines = read_log(tmp_path / "failed_debug.log.gz").splitlines()
    assert {line for line in lines if "Skipped locus" in line} == {
        "    Skipped locus. No usable reads reached genotyping.",
        "    Skipped locus. Insufficient usable read support (locus depth 12, --min-reads 20).",
    }
    assert "Loci in catalog selection 2 | Attempted 1 | Called 0 | Skipped 2" in lines

    with pysam.VariantFile(str(tmp_path / "failed.vcf")) as vcf:
        if gvcf:
            uncovered = next(vcf)
            assert "FAIL" in uncovered.filter
            assert uncovered.samples[0]["RAL"] == (".",)
            assert uncovered.samples[0]["RAF"] == (".",)
        low_depth, = vcf
        assert "LESS_READS" in low_depth.filter
        assert low_depth.samples[0]["RAL"] == (".", ".", "6")
        assert low_depth.samples[0]["RAF"] == (".", ".", "12")
