"""Calls must not depend on how loci are split into chunks (threads).

SNPs inside repeat loci are not used for phasing. That rule must use the catalogue loci the read
overlaps, not whichever loci happen to be open in the worker, and the per-read catalogue lookup must
not stop at the chunk end. Otherwise a SNP inside a locus that belongs to a neighbouring chunk leaks
into phasing near chunk boundaries, and SN/GT change with -t.
"""
import gzip
import os
import random
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest
from sortedcontainers import SortedList

from ATARVA.md_utils import update_snps

REPO = Path(__file__).resolve().parent.parent

# --- synthetic contig: two repeat loci, L1 (long CA repeat) and L2 (CAG repeat) 700 bp apart ---
CONTIG_LEN = 4000
L1 = (1000, 1300, "CA")
L2 = (2000, 2030, "CAG")

rng = random.Random(11)
REF = [rng.choice("ATC") for _ in range(CONTIG_LEN)]        # flanks: no G, no CA/CAG repeats
for start, end, motif in (L1, L2):
    for i in range(start, end):
        REF[i] = motif[(i - start) % len(motif)]
REF = "".join(REF)

FLANK_SNPS = [500, 700, 1500, 1700, 2500, 2700, 3200]      # het SNPs outside both loci (alt G)
IN_L1_SNP = 1150                                            # inside L1, within --snp-dist of L2
IN_L2_SNP = 2010                                            # inside L2, within --snp-dist of L1


def alt_base(pos):
    return "G" if REF[pos] != "G" else "T"


def make_cs_read(name, start, alts):
    """Read from `start` to the contig end, full-length match, substitutions at `alts`, short cs tag."""
    seq = list(REF[start:])
    cs, last = [], start
    for pos in sorted(alts):
        seq[pos - start] = alt_base(pos)
        if pos > last:
            cs.append(f":{pos - last}")
        cs.append(f"*{REF[pos].lower()}{alt_base(pos).lower()}")
        last = pos + 1
    if last < CONTIG_LEN:
        cs.append(f":{CONTIG_LEN - last}")
    a = pysam.AlignedSegment()
    a.query_name = name
    a.query_sequence = "".join(seq)
    a.flag = 0
    a.reference_id = 0
    a.reference_start = start
    a.mapping_quality = 60
    a.cigartuples = [(0, CONTIG_LEN - start)]
    a.query_qualities = pysam.qualitystring_to_array("?" * (CONTIG_LEN - start))   # Q30
    a.set_tags([("NM", len(alts)), ("cs", "".join(cs))])
    return a


def build(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{REF}\n")
    pysam.faidx(str(fa))
    bed = tmp_path / "loci.bed"
    bed.write_text("".join(f"chrT\t{s}\t{e}\t{m}\n" for s, e, m in (L1, L2)))
    bed_gz = pysam.tabix_index(str(bed), preset="bed", force=True)
    hap_a = FLANK_SNPS + [IN_L1_SNP, IN_L2_SNP]
    reads = [make_cs_read(f"a{i}", 2 * i, hap_a) for i in range(10)] + \
            [make_cs_read(f"b{i}", 2 * i + 1, []) for i in range(10)]
    unsorted = tmp_path / "unsorted.bam"
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chrT", "LN": CONTIG_LEN}]}
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for r in reads:
            out.write(r)
    bam = tmp_path / "reads.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    return fa, bed_gz, bam


def genotype(tmp_path, fa, bed, bam, threads):
    out = tmp_path / f"t{threads}.vcf"
    # Leave room for every candidate so the reported count can detect a leaked SNP.
    snp_count = len(FLANK_SNPS) + 2
    result = subprocess.run(
        [sys.executable, "-m", "ATARVA.core", "genotype", "-f", str(fa), "-b", str(bam), "-r", str(bed),
         "-o", str(out), "-t", str(threads), "--snp-count", str(snp_count), "--detailed"],
        cwd=REPO, capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": "0"},
    )
    assert result.returncode == 0, result.stderr
    with gzip.open(tmp_path / f"t{threads}_reads.tsv.gz", "rt") as report:
        header, *rows = report.read().splitlines()
    assert header.startswith("#CHROM\tSTART\tEND\t")
    assert all(len(row.split("\t")) == 12 for row in rows)
    assert {int(row.split("\t")[1]) for row in rows} == {L1[0], L2[0]}
    assert not list(tmp_path.glob(f".t{threads}_reads_*.tsv.gz"))
    recs = [l.rstrip("\n").split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    return {int(r[1]) - 1: dict(zip(r[8].split(":"), r[9].split(":"))) for r in recs}


@pytest.fixture(scope="module")
def calls(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("chunks")
    fa, bed, bam = build(tmp)
    return {t: genotype(tmp, fa, bed, bam, t) for t in (1, 2)}


def test_two_chunks_split_between_loci():
    """Premise: with 2 threads the splitter puts L1 and L2 in different chunks."""
    import tempfile
    from ATARVA.genotype import splitregions_density
    with tempfile.TemporaryDirectory() as d:
        bed = Path(d) / "loci.bed"
        bed.write_text("".join(f"chrT\t{s}\t{e}\t{m}\n" for s, e, m in (L1, L2)))
        with pysam.TabixFile(pysam.tabix_index(str(bed), preset="bed", force=True)) as tbx:
            chunks = splitregions_density(tbx, ["chrT"], 2, 2, 4000, 10)
    assert [[r[1][0] for r in c] for c in chunks] == [[L1[0]], [L2[0]]]


def test_both_loci_phased_by_snps(calls):
    """Premise: both loci are called and phased with SNPs, so SN is meaningful."""
    for t in (1, 2):
        assert set(calls[t]) == {L1[0], L2[0]}
        for s in calls[t].values():
            assert s["SN"] not in (".", "0"), s


@pytest.mark.parametrize("locus", [L1[0], L2[0]], ids=["L1_chunk_end", "L2_chunk_start"])
def test_calls_identical_across_thread_counts(calls, locus):
    assert calls[2][locus] == calls[1][locus]


def test_snps_inside_loci_never_used(calls):
    """Only the flank SNPs within --snp-dist (3 kb) may phase a locus; the SNPs inside L1/L2 never do."""
    for t in (1, 2):
        for start, end, _ in (L1, L2):
            in_window = [p for p in FLANK_SNPS if start - 3000 < p < end + 3000]
            assert int(calls[t][start]["SN"]) == len(in_window), (t, start, calls[t][start])


# --- unit level: update_snps (cs path) ---

def _update(read_loci, open_keys, pos):
    loci_info = {k: SimpleNamespace(start=s, end=e) for k, (s, e) in open_keys.items()}
    snp_data, sorted_snps = {}, SortedList()
    read = SimpleNamespace(index=0, loci=read_loci, loci_checker=None, query_qualities=[30] * 5000, query_sequence="G" * 5000,
                           ref_start=0)
    read_data = {0: SimpleNamespace(no_snps=set(), snps=set(), start=0, end=5000)}
    update_snps(snp_data, sorted_snps, list(open_keys), loci_info, read_data, set(), 20, False, read, pos, pos, {},
                False)
    return pos in snp_data


def test_update_snps_skips_snp_inside_overlapped_locus_that_is_not_open():
    """The read overlaps a locus that is not open in this worker (e.g. it belongs to the previous chunk)."""
    assert not _update(read_loci=[(1000, 1300)], open_keys={}, pos=1150)


def test_update_snps_keeps_snp_outside_loci():
    assert _update(read_loci=[(1000, 1300)], open_keys={"L": (1000, 1300)}, pos=1500)


def test_update_snps_skips_snp_inside_open_locus():
    assert not _update(read_loci=[(1000, 1300)], open_keys={"L": (1000, 1300)}, pos=1150)
