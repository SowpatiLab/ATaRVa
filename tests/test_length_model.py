"""Tests for the per-sample homopolymer length model (ATARVA/length_model.py)."""
import math
import pickle
import random
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from ATARVA import length_model as lm

CORE = Path(__file__).resolve().parent.parent / "ATARVA" / "core.py"
ERRORS = {-2: 0.05, -1: 0.20, 0: 0.60, 1: 0.12, 2: 0.03}


def draw(rng, length, n):
    counts = {}
    for d in rng.choices(list(ERRORS), weights=list(ERRORS.values()), k=n):
        counts[length + d] = counts.get(length + d, 0) + 1
    return counts


def simulated_loci(n=6000, variant_frac=0.1, seed=1, bases="AT"):
    rng, loci = random.Random(seed), []
    for i in range(n):
        ref = rng.randint(7, 24)
        true = ref + (rng.choice((-3, -2, -1, 1, 2, 3)) if rng.random() < variant_frac else 0)
        loci.append((bases[i % len(bases)], ref, draw(rng, true, 25)))
    return loci


@pytest.fixture(scope="module")
def rates():
    return lm.learn_rates(simulated_loci())


def prob(rates, base, length, d):
    return math.exp(rates.log_prob(base, length)(length + d))


# --- finding homopolymers and measuring reads ---

def test_find_homopolymers_skips_short_runs_and_neighbouring_repeats():
    seq = "GC" + "A" * 9 + "CGTCAGTC" + "T" * 6 + "GCATG" + "T" * 8 + "CA" * 5 + "GTCGATC" + "G" * 7 + "ATC"
    found = lm.find_homopolymers(seq, 100)
    assert (102, 111, "A") in found
    assert [b for _, _, b in found].count("T") == 1      # the 6 bp run is too short
    assert found[-1][2] == "G" and found[-1][1] - found[-1][0] == 7


def test_find_homopolymers_skips_runs_at_the_window_edge():
    assert lm.find_homopolymers("A" * 10 + "GCTGC", 0) == []
    assert lm.find_homopolymers("GCTGC" + "A" * 10, 0) == []


@pytest.mark.parametrize("cigar, expected", [
    ([(0, 60)], 10),
    ([(0, 22), (2, 2), (0, 36)], 8),
    ([(0, 22), (1, 3), (0, 38)], 13),
    ([(4, 7), (7, 20), (8, 1), (7, 39)], 10),
    ([(0, 15), (2, 20), (0, 25)], None),                 # the read has no base next to the repeat
])
def test_read_length_over_a_repeat(cigar, expected):
    # reference repeat at 20-30, read aligned from 0
    assert lm.read_lengths(cigar, 0, [20], [30]) == [expected]


# --- learning ---

def test_known_rates_are_recovered_despite_real_variants(rates):
    for length in (10, 13, 16):
        for d, p in ERRORS.items():
            assert prob(rates, "A", length, d) == pytest.approx(p, abs=0.03)


def test_one_round_removes_most_of_the_variant_noise():
    loci = simulated_loci(variant_frac=0.3)
    anchored = lm.anchored_rates(loci)
    assert abs(prob(lm.learn_rates(loci), "A", 13, 0) - 0.60) < abs(prob(anchored, "A", 13, 0) - 0.60)


def test_rates_are_smoothed_between_length_steps():
    rng, loci = random.Random(3), []
    for _ in range(3000):
        loci.append(("A", 13, {13: 24, 12: 6}))
        loci.append(("A", 16, {16: 12, 15: 18}))
    r = lm.anchored_rates(loci)
    p13, p14, p15, p16 = (prob(r, "A", n, 0) for n in (13, 14, 15, 16))
    assert p13 > p14 > p15 > p16
    assert p14 == pytest.approx(2 / 3 * p13 + 1 / 3 * p16, abs=1e-6)


def test_probabilities_sum_to_one_within_the_table(rates):
    for length in (0, 5, 9, 14, 30, 80):
        assert sum(math.exp(x) for x in rates.table("A", length)) == pytest.approx(1)


def test_base_without_training_data_uses_the_other_base(rates):
    assert rates.table("G", 13) == rates.table("A", 13)


def test_very_long_alleles_and_large_errors_are_scored(rates):
    f = rates.log_prob("T", 200)
    assert f(200) > f(150) > f(20) > -math.inf


def test_rates_can_be_sent_to_workers(rates):
    copy = pickle.loads(pickle.dumps(rates))
    assert copy.table("A", 14) == rates.table("A", 14)


# --- one length against two ---

def test_single_length_scores_as_hom(rates):
    one = lm.score_lengths("A", [{12: 20}], rates)
    assert one.single == 12 and one.pair is None


def test_gain_matches_a_hand_calculation(rates):
    p = {d: prob(rates, "A", 10, d) for d in (0, 1)} | {-1: prob(rates, "A", 11, -1), "0b": prob(rates, "A", 11, 0)}
    one = max(15 * math.log(p[0]) + 15 * math.log(p[1]), 15 * math.log(p[-1]) + 15 * math.log(p["0b"]))
    two = 15 * math.log((p[0] + p[-1]) / 2) + 15 * math.log((p[1] + p["0b"]) / 2)
    s = lm.score_lengths("A", [{10: 15, 11: 15}], rates)
    assert s.pair == (10, 11) and s.gain == pytest.approx(two - one)


def test_clear_1bp_het_beats_one_length_when_reads_are_accurate():
    accurate = lm.anchored_rates([("A", n, {n: 18, n - 1: 1, n + 1: 1}) for n in range(7, 25)] * 50)
    s = lm.score_lengths("A", [{10: 15, 11: 15}], accurate)
    assert s.pair == (10, 11) and s.gain > 6


def test_stutter_is_not_a_second_length(rates):
    s = lm.score_lengths("A", [{11: 5, 12: 16, 13: 3}], rates)
    assert s.single == 12 and s.gain < 6


def test_snp_groups_keep_their_own_lengths(rates):
    s = lm.score_lengths("A", [{14: 2, 15: 10, 16: 1}, {11: 1, 12: 9, 13: 2}, {}], rates, phased=True)
    assert s.pair == (15, 12) and s.gain > 0.5


# --- the whole step ---

def write_sample(folder, n_repeats=150, tag="s", reads=14, contig="chr1", locus_motif="A"):
    rng = random.Random(5)
    spacer = lambda n: "".join(rng.choice(p) for p in (["ACG", "CGT", "AGT", "ACT"] * n)[:n])
    parts, sites, pos = [], [], 0
    for i in range(n_repeats):
        s = "GC" + spacer(56) + "GC"
        parts.append(s); pos += len(s)
        n = 8 + i % 9
        sites.append((pos, pos + n)); parts.append("AT"[i % 2] * n); pos += n
    parts.append("GC" + spacer(56) + "GC")
    ref = "".join(parts)
    fasta = folder / f"{tag}.fa"
    fasta.write_text(f">{contig}\n{ref}\n"); pysam.faidx(str(fasta))
    bam = folder / f"{tag}.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": len(ref)}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for r in range(reads):
            seq, cigar, at = [], [], 0
            for s, e in sites:
                d = rng.choices(list(ERRORS), weights=list(ERRORS.values()))[0]
                if d < 0:
                    seq.append(ref[at:e + d]); cigar += [(0, e + d - at), (2, -d)]
                else:
                    seq.append(ref[at:e] + ref[s] * d); cigar.append((0, e - at))
                    if d: cigar.append((1, d))
                at = e
            seq.append(ref[at:]); cigar.append((0, len(ref) - at))
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.query_sequence, a.flag = f"r{r}", "".join(seq), 0
            a.reference_id, a.reference_start, a.mapping_quality, a.cigartuples = 0, 0, 60, cigar
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)
    pysam.index(str(bam))
    bed = folder / f"{tag}.bed"
    bed.write_text("".join(f"{contig}\t{s}\t{e}\t{locus_motif}\t{len(locus_motif)}\n" for s, e in sites[:12]))
    pysam.tabix_index(str(bed), preset="bed", force=True)
    return fasta, bam, f"{bed}.gz"


def run(folder, sample, out, *extra):
    fasta, bam, bed = sample
    return subprocess.run([sys.executable, str(CORE), "genotype", "-f", str(fasta), "-b", str(bam), "-r", str(bed),
                           "-o", str(folder / out), *extra], capture_output=True, text=True)


def header_lines(path):
    return [l for l in Path(path).read_text().splitlines() if l.startswith("##hp_model")]


def records(path):
    return [l for l in Path(path).read_text().splitlines() if not l.startswith("#")]


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    folder = tmp_path_factory.mktemp("hp")
    return folder, write_sample(folder)


def test_rates_go_into_the_header_and_do_not_depend_on_threads(sample):
    folder, files = sample
    a, b = run(folder, files, "t1.vcf"), run(folder, files, "t4.vcf", "-t", "4")
    assert a.returncode == b.returncode == 0, a.stderr + b.stderr
    lines = header_lines(folder / "t1.vcf")
    assert lines and "status=learned" in lines[0]
    assert lines == header_lines(folder / "t4.vcf")
    assert records(folder / "t1.vcf") == records(folder / "t4.vcf")
    assert "Warning" in a.stderr                          # 100-999 homopolymers


def test_off_learns_nothing(sample):
    folder, files = sample
    r = run(folder, files, "off.vcf", "--hp-model", "off")
    assert r.returncode == 0, r.stderr
    assert header_lines(folder / "off.vcf") == ["##hp_model=status=off"]


def test_too_few_homopolymers_keeps_the_current_method(tmp_path):
    files = write_sample(tmp_path, n_repeats=30)
    r = run(tmp_path, files, "few.vcf")
    assert r.returncode == 0, r.stderr
    assert "status=too_few_loci" in header_lines(tmp_path / "few.vcf")[0]
    assert "too few" in r.stderr.lower()


def test_catalogue_without_homopolymers_skips_learning(tmp_path):
    files = write_sample(tmp_path, n_repeats=30, locus_motif="CAG")
    r = run(tmp_path, files, "none.vcf")
    assert r.returncode == 0, r.stderr
    assert header_lines(tmp_path / "none.vcf") == ["##hp_model=status=not_needed"]


@pytest.mark.parametrize("extra", [("--hp-model", "hifi"), ("--hp-model-loci", "999"), ("--hp-model-loci", "many")])
def test_bad_option_values_are_rejected(sample, extra):
    folder, files = sample
    r = run(folder, files, "bad.vcf", *extra)
    assert r.returncode != 0 and extra[0] in r.stderr


def test_sparse_genome_search_switches_to_the_catalogue(tmp_path, monkeypatch):
    fasta, bam, bed = write_sample(tmp_path)
    monkeypatch.setattr(lm, "genome_windows", lambda *a: iter(()))
    loci, info = lm.collect_loci(str(bam), "rb", str(fasta), bed, 1000, 5)
    assert info["source"] == "catalogue" and len(loci) >= 100
