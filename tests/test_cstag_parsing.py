"""parse_cstag must place every operation of a cs tag correctly, including the B and ~ gaps written by the softclip code."""
import random
from types import SimpleNamespace

from ATARVA import cstag_utils
from ATARVA.structures import ReadInfo, ReadLocusInfo


def random_operations(rng):
    """Random cs operations with their text, reference length and read length."""
    for _ in range(rng.randint(1, 40)):
        length = rng.choice((1, 2, 3, 9, 10, 11, 250))
        bases = ''.join(rng.choices('acgtn', k=length))
        yield rng.choice((
            (':', f':{length}', length, length),
            ('=', '=' + bases.upper(), length, length),
            ('*', '*' + ''.join(rng.choices('acgtn', k=2)), 1, 1),
            ('+', '+' + bases, 0, length),
            ('B', f'B{length}', 0, length),
            ('-', '-' + bases, length, 0),
            ('~', f'~{length}', length, 0),
        ))


def test_random_tags_give_the_generated_positions(monkeypatch):
    recorded = []
    monkeypatch.setattr(cstag_utils, 'update_multiple_snps', lambda *args, **kwargs: recorded.append(args[7]))
    rng = random.Random(5)
    for _ in range(2000):
        softclip = rng.choice((0, 7))
        rpos, qpos = 100, softclip
        tag, snps, deletions = '', [], []
        for operation, text, ref_length, read_length in random_operations(rng):
            tag += text
            if operation == '*':
                snps.append((rpos, qpos))
            elif operation in '-~':
                deletions += [rpos, rpos + ref_length]
            rpos += ref_length
            qpos += read_length

        locus = (rpos + 100, rpos + 110)        # beyond the read end: only the positions along the tag matter here
        read = SimpleNamespace(index=1, chrom='chr1', ref_start=100, cs_tag=tag, query_sequence='A' * qpos, query_qualities=[30] * qpos,
                               cigartuples=[(4, softclip), (0, 1)] if softclip else [(0, 1)], loci=[locus], loci_coords=[locus],
                               loci_keys=['locus'], left_flanks=[0], right_flanks=[0], loci_data={'locus': ReadLocusInfo()})
        data = ReadInfo(start=100, end=rpos)
        cooper = SimpleNamespace(haploid=False, args=SimpleNamespace(snp_qual=20), cooper_snp_data={}, cooper_sorted_snps=[], cooper_read_data={1: data},
                                 cooper_loci_keys=[], cooper_loci_info={}, prev_reads=set(), ref=None)
        cstag_utils.parse_cstag(cooper, read)
        assert recorded.pop() == snps, tag
        assert list(data.dels) == deletions, tag
