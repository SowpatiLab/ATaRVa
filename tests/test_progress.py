"""The single-thread progress bar must end at exactly the number of loci.

A locus with no reads followed by a genotyped locus (< 1 Mb apart) leaves the genotyped record
waiting in Cooper.genotyped_loci until the final flush loop prints it; that locus is already
counted when it is genotyped and must not be counted again there.
"""
import re
import subprocess
import sys

import pysam
import pytest

from test_haplotag import CORE, MOTIF, REF_SEQ, REPEAT_END, REPEAT_START, build_inputs, make_read

NOREAD_START, NOREAD_END = 100, 130          # inside the left flank; no read starts before 500


def run_two_loci(tmp_path, extra_args):
    reads = [make_read(f"r{i}", 500 + 2 * i, expanded=(i % 2 == 0)) for i in range(20)]
    fa, _, bam = build_inputs(tmp_path, reads)
    bed = tmp_path / "two_loci.bed"
    bed.write_text(f"chrT\t{NOREAD_START}\t{NOREAD_END}\t{REF_SEQ[NOREAD_START:NOREAD_START + 3]}\t3\n"
                   f"chrT\t{REPEAT_START}\t{REPEAT_END}\t{MOTIF}\t{len(MOTIF)}\n")
    bed_gz = pysam.tabix_index(str(bed), preset="bed", force=True)
    vcf = tmp_path / "out.vcf"
    result = subprocess.run(
        [sys.executable, str(CORE), "genotype", "-f", str(fa), "-b", str(bam), "-r", bed_gz,
         "-o", str(vcf), "-t", "1", *extra_args],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    records = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
    bar = [s for s in result.stderr.replace("\r", "\n").splitlines() if s.startswith("Processing")]
    assert bar, f"no progress bar on stderr:\n{result.stderr}"
    return records, re.search(r"(\d+/\S+)\s*$", bar[-1]).group(1)   # bar_format ends in {n_fmt}/{total_fmt}


@pytest.mark.parametrize("extra_args, n_records", [([], 1), (["--gvcf"], 2)])
def test_progress_counts_each_locus_once(tmp_path, extra_args, n_records):
    records, final = run_two_loci(tmp_path, extra_args)
    assert len(records) == n_records
    assert records[-1][1] == str(REPEAT_START + 1) and records[-1][6] == "PASS"
    assert final == "2/2", f"progress bar ended at {final!r}, expected '2/2'"
