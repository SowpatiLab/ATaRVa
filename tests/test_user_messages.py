"""User-facing diagnostics and README generation should match their documented behavior."""
import argparse
import shlex
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest
import test_empty_bam

from ATARVA import version
from ATARVA.baseline import Cooper
from ATARVA.genotype import genotype_parser
from ATARVA.readers import bam_check, check_alnfile

empty_inputs = test_empty_bam.empty_inputs


@pytest.mark.parametrize("annotation, message", [
    ("cs", "Detected cs tag"),
    ("MD", "Detected MD tag"),
    ("eqx", "Detected extended CIGAR"),
    (None, "No cs/MD tags or extended CIGAR detected in 1 sampled read"),
    ("empty", "No eligible mapped reads found"),
])
def test_alignment_diagnostics_go_to_stderr(tmp_path, capsys, annotation, message):
    bam = tmp_path / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        if annotation != "empty":
            read = pysam.AlignedSegment()
            read.query_name = "read1"
            read.reference_id = 0
            read.reference_start = 10
            read.query_sequence = "A" * 10
            read.cigarstring = "10=" if annotation == "eqx" else "10M"
            if annotation == "cs":
                read.set_tag("cs", ":10")
            elif annotation == "MD":
                read.set_tag("MD", "10")
            out.write(read)
    pysam.index(str(bam))

    length = check_alnfile(str(bam), SimpleNamespace(aln_format="rb", fasta=None))
    captured = capsys.readouterr()
    assert length == (0.0 if annotation == "empty" else 10.0)
    assert captured.out == ""
    assert message in captured.err


def test_sort_guidance_is_a_valid_command_for_paths_with_spaces(tmp_path, capsys):
    bam = tmp_path / "unsorted reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "queryname"}, "SQ": [{"SN": "chr1", "LN": 100}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header):
        pass
    with pytest.raises(SystemExit) as error:
        bam_check(str(bam), "rb", None)
    assert error.value.code == 1
    guidance = next(line for line in capsys.readouterr().err.splitlines() if line.startswith("Use: "))
    assert shlex.split(guidance[5:]) == [
        "samtools", "sort", "-o", str(tmp_path / "sorted_unsorted reads.bam"), str(bam)
    ]


def test_version_update_preserves_template_docs_and_root_links(tmp_path, monkeypatch):
    root = Path(__file__).resolve().parent.parent
    (tmp_path / "ATARVA").mkdir()
    (tmp_path / "lib").mkdir()
    (tmp_path / "pyproject.toml").write_text('[project]\nversion = "0.0.0"\n')
    (tmp_path / "lib/README.md").write_text((root / "lib/README.md").read_text())
    monkeypatch.setattr(version, "__file__", str(tmp_path / "ATARVA/version.py"))

    version.update_version("9.9.9")

    generated = (tmp_path / "README.md").read_text()
    assert generated == (root / "README.md").read_text().replace(f"PyPI-v{version.__version__}-", "PyPI-v9.9.9-")
    assert 'version = "9.9.9"' in (tmp_path / "pyproject.toml").read_text()


def test_each_sample_has_its_own_debug_log(tmp_path, empty_inputs, monkeypatch):
    fasta, regions, bam, _, _ = empty_inputs
    parser = argparse.ArgumentParser()
    genotype_parser(parser.add_subparsers())
    args = parser.parse_args(["genotype", "-f", str(fasta), "-b", str(bam),
                              "-r", regions, "--debug-mode"])
    args.aln_format = "rb"
    args.karyotype = [False, False]

    def log_sample(self, region_range, cidx):
        self.logger.debug("sample_idx=%s", self.sample_idx)

    monkeypatch.setattr(Cooper, "cooper_readmode", log_sample)
    for index in range(2):
        output = tmp_path / f"sample{index}"
        Cooper(str(bam), [("chr1", (100, 120), (100, 120))], args, str(output), index, 0)
        assert output.with_name(output.name + "_debug.log").read_text() == f"DEBUG - sample_idx={index}\n"
