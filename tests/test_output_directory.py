"""Multiple samples must receive distinct files in an automatically created directory."""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pysam
import pytest
import test_empty_bam

from ATARVA.genotype import resolve_output_directory


empty_inputs = test_empty_bam.empty_inputs
ROOT = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize("name, setup, expected", [
    ("results", None, "results"),
    ("nested/results", None, "nested/results"),
    ("results.vcf", None, "results"),
    ("nested/results.vcf", None, "nested/results"),
    ("results.vcf", "file", "results"),
    ("results.txt", "file", "results"),
    ("results.vcf", "directory", "results.vcf"),
    ("results.vcf/", None, "results.vcf"),
])
def test_output_directory_resolution(tmp_path, name, setup, expected):
    supplied = tmp_path / name
    if setup == "file":
        supplied.write_text("keep this file")
    elif setup == "directory":
        supplied.mkdir()
        (supplied / "keep.txt").write_text("keep this file")
    argument = str(supplied) + ('/' if name.endswith('/') else '')

    directory = resolve_output_directory(argument)

    assert directory == tmp_path / expected
    assert directory.is_dir()
    if setup == "file":
        assert supplied.read_text() == "keep this file"
    elif setup == "directory":
        assert (supplied / "keep.txt").read_text() == "keep this file"


def test_output_directory_collision_preserves_existing_file(tmp_path):
    path = tmp_path / "results"
    path.write_text("keep this file")
    with pytest.raises(FileExistsError):
        resolve_output_directory(str(path))
    assert path.read_text() == "keep this file"


@pytest.mark.parametrize("output_arg, threads", [("batch.vcf", 1), ("nested/results", 3), (None, 1)])
def test_multiple_bams_write_separate_outputs(tmp_path, empty_inputs, output_arg, threads):
    fasta, regions, bam, loci, _ = empty_inputs
    inputs = []
    for name in ("first", "second"):
        sample = tmp_path / f"{name}.bam"
        shutil.copyfile(bam, sample)
        shutil.copyfile(str(bam) + ".bai", str(sample) + ".bai")
        inputs.append(str(sample))
    command = [sys.executable, "-m", "ATARVA.core", "genotype", "-f", str(fasta),
               "-r", regions, "-b", *inputs, "-t", str(threads), "--gvcf", "--debug-mode", "--detailed"]
    if output_arg is not None:
        command += ["-o", str(tmp_path / output_arg)]
    result = subprocess.run(
        command, cwd=tmp_path,
        env=dict(os.environ, PYTHONPATH=os.pathsep.join([str(ROOT), os.environ.get("PYTHONPATH", "")])),
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    directory = tmp_path if output_arg is None else tmp_path / ("batch" if output_arg == "batch.vcf" else output_arg)
    for name in ("first", "second"):
        with pysam.VariantFile(str(directory / f"{name}.vcf")) as vcf:
            assert list(vcf.header.samples) == [name]
            assert [(r.chrom, r.info["START"], r.stop) for r in vcf] == loci
        assert (directory / f"{name}_debug.log").exists()
        assert (directory / f"{name}_reads.tsv").read_text().startswith("#CHROM\tSTART\tEND")
    if output_arg == "batch.vcf":
        assert not (tmp_path / "batch.vcf").exists()


def test_duplicate_sample_names_preserve_existing_output(tmp_path, empty_inputs):
    fasta, regions, bam, _, _ = empty_inputs
    inputs = []
    for name in ('a', 'b'):
        directory = tmp_path / name
        directory.mkdir()
        target = directory / 'reads.bam'
        shutil.copyfile(bam, target)
        shutil.copyfile(str(bam) + '.bai', str(target) + '.bai')
        inputs.append(str(target))
    output_dir = tmp_path / 'results'
    output_dir.mkdir()
    output = output_dir / 'reads.vcf'
    output.write_text('existing output')
    result = subprocess.run([sys.executable, '-m', 'ATARVA.core', 'genotype',
                             '-f', str(fasta), '-r', regions, '-b', *inputs,
                             '-o', str(output_dir)], cwd=ROOT, capture_output=True, text=True)
    assert result.returncode != 0
    assert 'duplicate sample name' in result.stderr
    assert output.read_text() == 'existing output'
