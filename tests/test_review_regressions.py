"""Regression cases for silent output loss and incorrect merge/consensus results."""
from pathlib import Path
import subprocess
import sys

import pysam
import pytest

from ATARVA import consensus
import ATARVA.merge as merge
from test_haplotag import build_inputs, make_read


@pytest.fixture
def merge_inputs(tmp_path, monkeypatch):
    fasta = tmp_path / 'ref.fa'
    fasta.write_text('>chr1\n' + 'AT' * 100 + '\n')
    pysam.faidx(str(fasta))
    bed = tmp_path / 'loci.bed'
    bed.write_text(''.join(f'chr1\t{x}\t{x+4}\tAT\t2\n' for x in (10, 20, 30, 40)))
    catalog = pysam.tabix_index(str(bed), preset='bed', force=True)
    handles = []
    monkeypatch.setattr(merge, '_H', handles)

    def run(rows, length_based=False, gvcf=False, threads=1):
        vcf = tmp_path / 'sample.vcf'
        vcf.write_text('##fileformat=VCFv4.2\n'
                       '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
                       + ''.join(f'chr1\t{x+1}\t.\tATAT\t{alt}\t.\tPASS\t'
                                 f'START={x};END={x+4};MOTIF=AT;AC=1;AN=2\t{fmt}\t{sample}\n'
                                 for x, alt, fmt, sample in rows))
        indexed = pysam.tabix_index(str(vcf), preset='vcf', force=True)
        handle = pysam.TabixFile(indexed)
        handles.append(handle)
        chunks, _ = merge.splitfile_threads(catalog, ['chr1'], threads)
        records = []
        try:
            for i, chunk in enumerate(chunks):
                _, output = merge.tamatr((i, catalog, str(fasta), chunk,
                                         ['GT', 'DP'], str(tmp_path), length_based, gvcf))
                with pysam.BGZFile(output, 'r') as stream:
                    records.extend(line.split('\t') for line in stream.read().decode().splitlines())
        finally:
            handles.pop().close()
        return records

    return run


def test_format_cache_reuses_correct_indexes(merge_inputs):
    records = merge_inputs([(10, 'ATATAT', 'GT:DP', '0/1:11'),
                            (20, 'ATATAT', 'GT:X:DP', '0/1:99:22'),
                            (30, 'ATATAT', 'GT:DP', '0/1:33')])
    assert [r[9] for r in records] == ['0/1:11', '0/1:22', '0/1:33']


@pytest.mark.parametrize('threads', [1, 2, 3, 6])
def test_merge_keeps_final_locus(merge_inputs, threads):
    records = merge_inputs([(10, 'ATATAT', 'GT:DP', '0/1:11'),
                            (40, 'ATATAT', 'GT:DP', '0/1:22')], threads=threads)
    assert [int(r[1]) for r in records] == [11, 41]


def test_catalog_only_gvcf_copy_number(merge_inputs):
    records = merge_inputs([(10, 'ATATAT', 'GT:DP', '0/1:11')], gvcf=True)
    assert len(records) == 4
    for record in records[1:]:
        assert 'REFCN=2' in record[7].split(';')
        assert not any(field.startswith('AC=') for field in record[7].split(';'))
        assert record[9] == './.:.'


@pytest.mark.parametrize('length_based', [False, True])
def test_merge_omits_legacy_ac_for_no_alt(merge_inputs, length_based):
    record, = merge_inputs([(10, '.', 'GT:DP', '0/0:12')], length_based=length_based)
    assert record[4] == '.'
    assert not any(field.startswith('AC=') for field in record[7].split(';'))
    assert 'AN=2' in record[7].split(';')


@pytest.mark.parametrize('gt,ac', [('1/1', '2'), ('0/1', '1')])
def test_length_merge_preserves_symbolic_deletion(merge_inputs, gt, ac):
    record, = merge_inputs([(10, '<DEL>', 'GT:DP', f'{gt}:12')], length_based=True)
    assert record[4] == '<DEL>'
    assert record[9] == f'{gt}:12'
    assert f'AC={ac}' in record[7].split(';')


@pytest.mark.parametrize('rows', [
    [(10, 14), (20, 24)],
    [(10, 60), (20, 24), (30, 34), (70, 74), (80, 84)],
])
@pytest.mark.parametrize('threads', [1, 2, 3, 6])
def test_split_merge_overlapping_loci(tmp_path, rows, threads):
    bed = tmp_path / 'nested.bed'
    bed.write_text(''.join(f'chr1\t{s}\t{e}\tAT\t2\n' for s, e in rows))
    catalog = pysam.tabix_index(str(bed), preset='bed', force=True)
    chunks, total = merge.splitfile_threads(catalog, ['chr1'], threads)
    observed = []
    with pysam.TabixFile(catalog) as tbx:
        for chunk in chunks:
            for chrom, first, last in chunk:
                for line in tbx.fetch(chrom, first[0], last[1]):
                    fields = line.split('\t')
                    start, end = int(fields[1]), int(fields[2])
                    if first[0] <= start <= last[0]:
                        observed.append((start, end))
    assert total == len(rows)
    assert observed == rows


def test_long_consensus_uses_numeric_median_length(monkeypatch):
    monkeypatch.setattr(consensus, 'POA_SKIP_BYTES', 1)
    assert consensus.consensus_seq_poa(['T' * 7001, 'A' * 7100, 'C' * 7200], False, {}) == 'A' * 7100


def test_locus_near_contig_start(tmp_path):
    fasta, _, bam = build_inputs(tmp_path, [make_read(f'r{i}', 0, False) for i in range(12)])
    bed = tmp_path / 'early.bed'
    bed.write_text('chrT\t5\t35\tCAG\t3\n')
    catalog = pysam.tabix_index(str(bed), preset='bed', force=True)
    output = tmp_path / 'early.vcf'
    result = subprocess.run([sys.executable, '-m', 'ATARVA.core', 'genotype', '-f', str(fasta),
                             '-b', str(bam), '-r', catalog, '-o', str(output)],
                            cwd=Path(__file__).resolve().parent.parent, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with pysam.VariantFile(str(output)) as vcf:
        record, = list(vcf)
        assert record.pos == 6
        assert record.samples['reads']['DP'] == 12
