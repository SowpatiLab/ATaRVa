"""Documented merge list options should work through the full CLI."""
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from ATARVA.merge import merge_chunks


@pytest.mark.parametrize("format_args, contig_args, expected_contigs", [
    (["GT", "DP"], ["chr2"], ["chr2"]),
    (["DP"], ["chr1", "chr2"], ["chr1", "chr2"]),
    (["GT,DP"], ["chr1,chr2"], ["chr1", "chr2"]),
    (["DP"], ["chr1,chrMissingB,chrMissingA"], None),
])
def test_merge_list_options(tmp_path, format_args, contig_args, expected_contigs):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\n" + "AT" * 50 + "\n>chr2\n" + "AT" * 50 + "\n")
    pysam.faidx(str(fasta))
    bed = tmp_path / "loci.bed"
    bed.write_text("chr1\t10\t14\tAT\t2\nchr2\t10\t14\tAT\t2\nchr2\t20\t24\tAT\t2\n")
    regions = pysam.tabix_index(str(bed), preset="bed", force=True)
    inputs = []
    for name in ("sample1", "sample2"):
        path = tmp_path / f"{name}.vcf"
        path.write_text(
            '##fileformat=VCFv4.2\n'
            '##contig=<ID=chr1,length=100>\n##contig=<ID=chr2,length=100>\n'
            '##INFO=<ID=START,Number=1,Type=Integer,Description="Start">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=MOTIF,Number=1,Type=String,Description="Motif">\n'
            '##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate copies">\n'
            '##INFO=<ID=AN,Number=1,Type=Integer,Description="Called copies">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + name + '\n'
            + ''.join(f'{chrom}\t11\t.\tATAT\tATATAT\t.\tPASS\tSTART=10;END=14;MOTIF=AT;AC=1;AN=2\tGT:DP\t0/1:12\n'
                      for chrom in ("chr1", "chr2"))
        )
        inputs.append(pysam.tabix_index(str(path), preset="vcf", force=True))

    output = tmp_path / "cohort.vcf"
    result = subprocess.run(
        [sys.executable, "-m", "ATARVA.core", "merge", "-i", *inputs,
         "-r", regions, "-f", str(fasta), "-o", str(output),
         "--format-keys", *format_args, "--contigs", *contig_args, "-t", "2"],
        cwd=Path(__file__).resolve().parent.parent, capture_output=True, text=True,
    )
    if expected_contigs is None:
        assert result.returncode != 0
        assert f"contigs missing from the tabix index for {regions}: chrMissingA, chrMissingB" in result.stderr
        assert "Traceback" not in result.stderr
        assert not output.with_suffix(".vcf.gz").exists()
        return
    assert result.returncode == 0, result.stderr
    loci = sum(1 if contig == "chr1" else 2 for contig in expected_contigs)
    assert "Opening VCF indexes | Chunks ready 2/2" in result.stderr
    assert f"Merging loci | {loci}/{loci} (100.0%) | Chunks complete 2/2" in result.stderr
    assert output.with_suffix(".vcf.gz.tbi").exists()
    with pysam.VariantFile(str(output) + ".gz") as vcf:
        records = list(vcf)
    assert [record.chrom for record in records] == expected_contigs
    for record in records:
        assert list(record.format) == ["GT", "DP"]
        for sample in record.samples.values():
            assert sample["GT"] == (0, 1)
            assert sample["DP"] == 12


def test_merge_worker_startup_error_reports_input_path(tmp_path):
    missing = tmp_path / "missing.vcf.gz"
    with pytest.raises(RuntimeError) as exc:
        merge_chunks([(0,)], [str(missing)], total_loci=1)
    assert f"Chunk 1 could not open input VCF {missing}" in str(exc.value)
