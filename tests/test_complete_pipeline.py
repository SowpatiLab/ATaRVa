import subprocess
import sys
from pathlib import Path

import pysam
import pytest

def split_values(text, cast=str):
    """'0.0,.' -> [0.0]   (a '.' means 'no value for this allele' and is skipped)."""
    return [cast(v) for v in text.split(',') if v != '.']

def extract_vcf_fields(vcf_file):
    """
    Extracts the CHROM, POS, REF, ALT, Allele, Meth and Meth_tag   fields from a VCF file.

    Parameters:
        vcf_file (str): Path to the VCF file.
    """
    extracted_data = {}
    with open(vcf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue  # Skip header lines
            columns = line.strip().split('\t')
            if len(columns) < 10:
                continue  # Skip malformed lines
            chrom = columns[0]
            ref = columns[3]
            alt = columns[4]
            info_field = dict(field.split('=', 1) for field in columns[7].split(';'))
            start = info_field['START']
            end = info_field['END']
            format_field = columns[8].split(':')
            sample_fields = columns[9].split(':')

            # Extract Allele, Meth, DS and Meth_tag from the SAMPLE field
            sample_dict = dict(zip(format_field, sample_fields))
            allele = split_values(sample_dict['AL'], int)
            meth = split_values(sample_dict['MA'], float)
            ds = split_values(sample_dict['DS'])
            meth_tag = split_values(sample_dict['MV'])

            extracted_data[f'{chrom}:{start}-{end}'] = (allele, meth, ds, meth_tag)
    return extracted_data

expected_data = {
'chr1:1000-1046': ([71, 75],
                    [],
                    ['TTTA-(TTTC)9-(TTTA)7-TTT','(CTT)2-TA-(TTTC)8-(TTTA)8-TTT'],
                    []),  # TTAT
'chr10:1000-1021': ([21, 13],
                    [],
                    ['(GGCT)5-G', 'CA-(CTGG)2-CTG'], 
                    []),  # GGA
'chr16:1000-1025': ([25, 25],
                    [],
                    ['TA-(GATG)5-GAT','(TGGA)6-T'],
                    []),  # TGGA
'chr2:1000-1053': ([67, 45],
                    [],
                    ['(TCTA)10-(TA)4-TC-(TA)6-TCTAT', '(TC)2-(TCTA)7-(TA)4-TCTAT'],
                    []),  # TCTA
'chr20:1000-3113': ([2118, 2118],
                    [0.23, 0.23],
                    [],
                    ['aaacaUcWTYPYaaYWWYTaaaYYaWaYYYaacaYYYWTUaYaaYUaaaYYYcYWcaYYWaWWaaaaaUaaYaaaaaaYaYTYaaaaYaaUaYWYYYYaYYYWYYYaYYWWaaYYWWaaaaaacaaaaaYYWaacYYcaaaaaaYRTRLGGHGCCGEEECGCCCAAACAAAAACCAAAAAACAEAACAACAAAAAAAAAAACACACAAAAAAAAAAACACAAACAAAAAAAACAAACAAAAAAAAA', 'aaacaUcWTYPYaaYWWYTaaaYYaWaYYYaacaYYYWTUaYaaYUaaaYYYcYWcaYYWaWWaaaaaUaaYaaaaaaYaYTYaaaaYaaUaYWYYYYaYYYWYYYaYYWWaaYYWWaaaaaacaaaaaYYWaacYYcaaaaaaYRTRLGGHGCCGEEECGCCCAAACAAAAACCAAAAAACAEAACAACAAAAAAAAAAACACACAAAAAAAAAAACACAAACAAAAAAAACAAACAAAAAAAAA']), 
'chr3:1000-1036': ([51, 48],
                    [0.0],
                    ['(AAGG)8-GGCGAGCAAGGAATGAAGG', '(AAGG)12'],
                    ['A']),  # CT
'chr4:1000-1093': ([108, 87],
                    [0.0, 0.0],
                    ['(CAG)24-CAACA-(GCC)2-ACC-(GCC)7-T', '(CAG)17-CAACA-(GCC)2-ACC-(GCC)7-T'],
                    ['AAAAAAAA','AAAAAAAA']),  # CAG
'chr7:1000-3007': ([2005, 2007],
                   [0.05,0.71],
                   [],
                   ['858EAAAAAAAAAAAAAAEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA**','8ztTg/8/////8/3/////3833/888833388zpz/zz883pgkgNEAAAAAAAA***']),
'chr9:1000-1026': ([26, 26],
                    [],
                    [],
                    []),  # AAAAT
'chrX:1000-1060': ([93],
                    [0.0],
                    ['(CGG)10-AGG-(CGG)9-AGG-(CGG)10'],
                    ['AAAAAAAAAAAAAAAFAAAAAAAAAAFAA'])
}

def assert_vcf_fields(vcf_file, expected_data):
    """
    Asserts that the extracted fields from a VCF file match the expected data.

    Parameters:
        vcf_file (str): Path to the VCF file.
        expected_data (dict): Expected data in the format {chrom_pos_end: (allele, meth, meth_tag)}.
    """
    extracted_data = extract_vcf_fields(vcf_file)
    assert extracted_data.keys() == expected_data.keys(), (
    f"Missing loci: {expected_data.keys() - extracted_data.keys()}\n"
    f"Unexpected loci: {extracted_data.keys() - expected_data.keys()}"
    )
    for locus_key in extracted_data:
        extracted_allele, extracted_meth, extracted_ds, extracted_meth_tag = extracted_data[locus_key]
        expected_allele, expected_meth, expected_ds, expected_meth_tag = expected_data[locus_key]
        if expected_ds == []: extracted_ds = []

        assert sorted(extracted_allele) == sorted(expected_allele), f"Allele mismatch for {locus_key}: expected {expected_allele}, got {extracted_allele}"
        assert sorted(extracted_ds) == sorted(expected_ds), f"DS mismatch for {locus_key}: expected {expected_ds}, got {extracted_ds}"
        assert sorted(extracted_meth) == sorted(expected_meth), f"Meth mismatch for {locus_key}: expected {expected_meth}, got {extracted_meth}"
        assert sorted(extracted_meth_tag) == sorted(expected_meth_tag), f"Meth_tag mismatch for {locus_key}: expected {expected_meth_tag}, got {extracted_meth_tag}"
        
@pytest.fixture(scope="module")
def pipeline_vcf(tmp_path_factory):

 
    test_dir = Path(__file__).parent.parent / "tests/test_data"

    # Input BAM file
    input_bam = test_dir / "test_reads.bam"
    input_bed = test_dir / "test_region.bed.gz"
    input_fasta = test_dir / "test_ref.fa"

    # Temporary output file
    output_vcf = tmp_path_factory.mktemp("complete_pipeline") / "output.vcf"
    
    # Execute the complete tool
    result = subprocess.run(
        [
            sys.executable,
            str(Path(__file__).resolve().parent.parent / "ATARVA" / "core.py"),
            "genotype",
            "-b", str(input_bam), "-r", str(input_bed),
            "-f", str(input_fasta), "-o", str(output_vcf),
            "--decompose", "--methviz", "--karyotype", "XY"
        ],
        capture_output=True,
        text=True
    )

    # Check successful execution
    assert result.returncode == 0, (
        f"Pipeline failed!\nSTDOUT:\n{result.stdout}\n"
        f"STDERR:\n{result.stderr}"
    )

    # Check output file
    assert output_vcf.exists(), "Output VCF was not generated"
    assert output_vcf.stat().st_size > 0, "Output VCF is empty"

    return output_vcf


def test_complete_pipeline(pipeline_vcf):
    assert_vcf_fields(pipeline_vcf, expected_data)


def test_vcf_header_matches_records(pipeline_vcf):
    with pysam.VariantFile(str(pipeline_vcf)) as vcf:
        for key in ("AL", "CN", "LPM", "LPS", "OL"):
            assert vcf.header.formats[key].number == "."
        assert vcf.header.formats["SN"].number == 1
        for key in ("LPS", "SQ", "FV", "PS"):
            assert vcf.header.formats[key].type == "Integer"

        records = {record.chrom: record for record in vcf}
        assert len(records["chrX"].samples[0]["AL"]) == 1
        assert "None" not in records["chr20"].samples[0]["AR"]
        assert records["chr9"].alts is None
        assert "AC" not in records["chr9"].info
        for record in records.values():
            sample = record.samples[0]
            if sample["SQ"] and sample["SQ"] != (None,):
                assert sample["SN"] == len(sample["SQ"])
