"""Empty indexed alignments should produce valid output without genotype calls."""
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest

from ATARVA.readers import check_alnfile


@pytest.fixture
def empty_inputs(tmp_path):
    sequences = {"chr1": "ACGT" * 40000, "chr2": "ACGT" * 100}
    fasta = tmp_path / "ref.fa"
    fasta.write_text("".join(f">{chrom}\n{seq}\n" for chrom, seq in sequences.items()))
    pysam.faidx(str(fasta))

    loci = [("chr1", 100, 120), ("chr1", 104, 112),
            ("chr1", 150000, 150020), ("chr2", 100, 120)]
    bed = tmp_path / "loci.bed"
    bed.write_text("".join(f"{chrom}\t{start}\t{end}\tACGT\t4\n" for chrom, start, end in loci))
    regions = pysam.tabix_index(str(bed), preset="bed", force=True)

    bam = tmp_path / "empty.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": chrom, "LN": len(seq)} for chrom, seq in sequences.items()]}
    with pysam.AlignmentFile(str(bam), "wb", header=header):
        pass
    pysam.index(str(bam))
    return fasta, regions, bam, loci, sequences


def test_empty_bam_read_length_is_zero(empty_inputs):
    fasta, _, bam, _, _ = empty_inputs
    args = SimpleNamespace(aln_format="rb", fasta=str(fasta))
    assert check_alnfile(str(bam), args) == 0.0


@pytest.mark.parametrize("threads", [1, 3])
@pytest.mark.parametrize("gvcf", [False, True])
def test_empty_bam_output(tmp_path, empty_inputs, threads, gvcf):
    fasta, regions, bam, loci, sequences = empty_inputs
    output = tmp_path / "out.vcf"
    command = [sys.executable, "-m", "ATARVA.core", "genotype",
               "-f", str(fasta), "-r", regions, "-b", str(bam),
               "-o", str(output), "-t", str(threads)]
    if gvcf:
        command.append("--gvcf")
    result = subprocess.run(command, cwd=Path(__file__).resolve().parent.parent,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert "Traceback" not in result.stderr
    assert result.stdout == ""
    assert "max_reads 100" in result.stderr
    assert "flank 10" in result.stderr
    assert "Elapsed time:" in result.stderr
    with pysam.VariantFile(str(output)) as vcf:
        assert list(vcf.header.samples) == ["empty"]
        records = list(vcf)

    if not gvcf:
        assert records == []
        return

    assert [(r.chrom, r.info["START"], r.stop) for r in records] == loci
    for record, (chrom, start, end) in zip(records, loci):
        assert record.ref == sequences[chrom][start:end]
        assert record.alts is None
        assert set(record.filter) == {"FAIL"}
        assert record.info["AN"] == 0
        sample = record.samples["empty"]
        assert sample["DP"] == 0
        assert all(allele is None for allele in sample["GT"])
