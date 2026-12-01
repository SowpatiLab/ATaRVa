"""Chunk boundaries must assign each catalog row exactly once."""
import pytest

from ATARVA.genotype import splitregions_density


class Catalog:
    def __init__(self, contigs):
        self.contigs = contigs

    def fetch(self, contig):
        return iter(f"{contig}\t{start}\t{end}\tAC" for start, end in self.contigs[contig])


@pytest.mark.parametrize("contigs, threads", [
    ({"chr1": [(100, 200), (200000, 200100)]}, 2),
    ({"chr1": [(100, 110), (200, 210), (300, 310), (400, 410)]}, 2),
    ({"chr1": [(100, 300), (110, 250), (120, 260), (500, 510)]}, 4),
    ({"chr1": [(100, 1000), (200, 300), (200, 400)]}, 3),
    ({"empty": [], "chr1": [(100, 200)], "chr2": [(100, 200)]}, 3),
    ({"chr1": [(100, 200)]}, 5),
    ({"chr1": []}, 3),
])
def test_chunks_cover_catalog_once(contigs, threads):
    total = sum(len(rows) for rows in contigs.values())
    chunks = splitregions_density(Catalog(contigs), list(contigs), total, threads, 1000, 10)

    assert len(chunks) == threads
    observed = []
    for chunk in chunks:
        for chrom, first, last in chunk:
            assert first[0] <= last[0] < last[1]
            rows = [(s, e) for s, e in contigs[chrom] if first[0] <= s <= last[0]]
            assert rows
            assert first == rows[0]
            assert last[1] == max(e for _, e in rows)
            observed.extend((chrom, s, e) for s, e in rows)
    assert observed == [(chrom, s, e) for chrom, rows in contigs.items() for s, e in rows]


def test_chunk_size_counts_rows_before_the_boundary():
    catalog = Catalog({"chr1": [(100, 110), (200, 210), (300, 310), (400, 410)]})
    chunks = splitregions_density(catalog, ["chr1"], 4, 2, 1000, 10)
    assert chunks == [
        (["chr1", (100, 110), (200, 210)],),
        (["chr1", (300, 310), (400, 410)],),
    ]


@pytest.mark.parametrize("read_size, n_ranges", [(1000, 2), (100000, 1)])
def test_sparse_gap_depends_on_read_size(read_size, n_ranges):
    catalog = Catalog({"chr1": [(100, 200), (200000, 200100)]})
    chunks = splitregions_density(catalog, ["chr1"], 2, 1, read_size, 10)
    assert len(chunks[0]) == n_ranges


def test_flank_keeps_nearby_loci_in_the_same_chunk():
    catalog = Catalog({"chr1": [(100, 110), (120, 130), (135, 145), (200, 210)]})
    chunks = splitregions_density(catalog, ["chr1"], 4, 2, 1000, 10)
    assert chunks[0] == (["chr1", (100, 110), (135, 145)],)
    assert chunks[1] == (["chr1", (200, 210), (200, 210)],)


def test_empty_alignment_has_no_read_size():
    catalog = Catalog({"chr1": [(100, 200)]})
    assert splitregions_density(catalog, ["chr1"], 1, 1, None, 10) == [
        (["chr1", (100, 200), (100, 200)],),
    ]


@pytest.mark.parametrize("threads", [0, -1])
def test_threads_must_be_positive(threads):
    with pytest.raises(ValueError, match="threads"):
        splitregions_density(Catalog({}), [], 0, threads, 1000, 10)
