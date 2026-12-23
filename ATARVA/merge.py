#!/usr/bin/env python3
"""
Merge many single-sample tandem-repeat VCFs into one multi-sample VCF,
splitting work into chunks with ~equal numbers of loci.

Strategy
  * inputs: bgzipped + tabix-indexed single-sample VCFs from the SAME locus catalog
  * catalog: catalog file
  * an indexed reference FASTA is required with the catalog
  * the catalog is scanned to place chunk boundaries;
    chunks may span contigs, with inclusive zero-based catalog-start bounds
  * each worker opens all inputs once, k-way merges its segments with a heap,
    and writes a BGZF-compressed part file
  * parts are concatenated byte-wise (valid BGZF) in chunk order and tabix-indexed
  * locus key = (START, END, MOTIF, REF); ALT alleles unioned by sequence, GT remapped
  * missing loci -> ./.

Requirements: pysam.   For thousands of inputs:  ulimit -n 65536
Memory note: each open TabixFile holds its index in RAM -> ~ threads x samples x index size.
"""
import argparse
import heapq
import os
import re
import shutil
import sys
import tempfile
import pysam
import numpy as np
from collections     import Counter
from multiprocessing import get_context
from concurrent.futures         import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from contextlib import ExitStack
from datetime   import timedelta
from time       import monotonic
from tqdm       import tqdm


from ATARVA.baseline import PysamWarningCapture
from ATARVA.readers import tabix_check

END_RE       = re.compile(r"(?:^|;)END=(\d+)")
START_RE     = re.compile(r"(?:^|;)START=(\d+)")
MOTIF_RE     = re.compile(r"(?:^|;)MOTIF=([^;]+)")
TRID_RE      = re.compile(r"(?:^|;)ID=([^;]+)")
GT_SPLIT     = re.compile(r"([/|])")
DEFAULT_KEYS = ['GT', 'AL', 'CN', 'LPM', 'LPS', 'AR', 'SD', 'DP', 'SN', 'SQ', 'MA', 'MR', 'DS', 'MV', 'OL', 'FV', 'PS']
FLUSH_EVERY  = 100
PROGRESS_BATCH = 256
PROGRESS_INTERVAL = 30

_H = []  # per-process tabix handles used by tamatr


def merge_parser(subparsers):
    """
    Merge ATaRVa VCF files over specified regions.

    :param subparsers: ArgumentParser subparsers object
    :return: None
    """

    parser = subparsers.add_parser("merge", help="merging multiple ATaRVa VCF files over specified regions", description="Merge ATaRVa VCF files",
                                   formatter_class=argparse.RawDescriptionHelpFormatter)
    parser._action_groups.pop()

    required = parser.add_argument_group('Required arguments')
    required.add_argument('-i', '--vcfs', nargs='+', required=True, metavar="<FILE>", help="bgzipped, tabix-indexed single-sample ATaRVa VCF files to merge")
    required.add_argument('-r', '--regions',         required=True, metavar='<FILE>', help="bgzipped + tabix-indexed regions file. Prepare: sort with bedtools"
                                                                                           "→ bgzip → tabix index. Include with reference fasta file.")
    required.add_argument('-f', '--fasta',           required=True, metavar='<FILE>', help="input reference fasta file. Required with the regions catalog. "
                                                                                           "Prepare: samtools faidx.")
    required.add_argument('-o', '--out',  type=str,  required=True, metavar='<FILE>', help="output bgzipped VCF path; .gz is appended if absent and a tabix index is created")

    optional = parser.add_argument_group('Optional arguments')
    optional.add_argument('--contigs',       nargs='+', help="contigs to merge, e.g. chr1 chr12 [default: contigs present in input VCF indexes]")
    optional.add_argument('--format-keys',   nargs='+', metavar='<STR>', default=','.join(DEFAULT_KEYS), help=f"FORMAT keys to keep in output. GT is by default part of the"
                                                                                                              f" output. (default: {','.join(DEFAULT_KEYS)}).")

    optional.add_argument('--length-based',  action='store_true', help="Merge genotypes based on their lengths instead of their sequence. "
                                                                       "Please note that this option leads to loss of sequence information of "
                                                                       "individual alleles as a consensus is generated for alleles of the same length. (default: False)")
    optional.add_argument('--gvcf',          action='store_true', help="include catalog loci absent from all inputs on the selected contigs [default: False]")
    optional.add_argument('-t', '--threads', type=int,  metavar='<INT>', default=1,    help="number of worker processes [default: 1]")

    if (len(sys.argv) == 2) and (sys.argv[1] == 'merge'):
        parser.print_help()
        sys.exit()

    parser.set_defaults(func=run_merge)


def init_worker(paths, opened, processed):
    global _input_paths, _opened, _processed
    _input_paths, _opened, _processed = paths, opened, processed


def merge_chunk(job):
    """Open inputs inside the task so startup errors reach the parent."""
    global _H
    cid = job[0]
    _opened[cid] = 0
    with ExitStack() as handles:
        _H = []
        try:
            with PysamWarningCapture(os.devnull):
                for i, path in enumerate(_input_paths):
                    try:
                        _H.append(handles.enter_context(pysam.TabixFile(path)))
                    except (OSError, ValueError) as error:
                        raise RuntimeError(f'Chunk {cid + 1} could not open input VCF {path}: {error}') from error
                    _opened[cid] = i + 1
            return tamatr(job, _processed)
        finally:
            _H = []


def read_header(path):
    """Read header and contig list from a bgzipped + tabix-indexed VCF file."""
    with PysamWarningCapture(os.devnull):
        tbx     = pysam.TabixFile(path)
        hdr     = list(tbx.header)
        contigs = list(tbx.contigs)
    tbx.close()
    return hdr, contigs


def sample_name(header_lines):
    """Return the sample name from a VCF header."""
    chrom_line = [h for h in header_lines if h.startswith("#CHROM")][0]
    return chrom_line.rstrip("\n").split("\t")[9]


def vcf_iter(tbx, contig, lo, hi):
    """Yield (key, fields) for VCF records whose zero-based START is in [lo, hi]."""
    try:
        it = tbx.fetch(contig, lo, hi + 1)        # end is exclusive in pysam tbx.fetch
    except ValueError:  # contig absent in this file
        return
    for line in it:
        f      = line.split("\t")
        pos    = int(f[1])
        start  = START_RE.search(f[7])
        start  = int(start.group(1)) if start else pos - 1
        if start < lo: continue
        if start > hi: break
        end    = END_RE.search(f[7])
        end    = int(end.group(1)) if end else pos - 1 + len(f[3])
        motif  = MOTIF_RE.search(f[7])
        motif  = motif.group(1)
        # _id    = TRID_RE.search(f[7])
        # _id    = _id.group(1) if _id else f"{f[0]}:{start}-{end}-{motif}"
        ref_seq = f[3]
        yield (start, end, motif, ref_seq), f


def catalog_iter(tbx, contig, lo, hi, fasta):
    """Yield (key, fields) for catalog records whose zero-based start is in [lo, hi]."""
    try:
        it = tbx.fetch(contig, lo, hi + 1)      # end is exclusive in pysam tbx.fetch
    except ValueError:  # contig absent in this file
        return
    for line in it:
        f      = line.split("\t")
        start  = int(f[1])
        end    = int(f[2])
        motif  = f[3]
        # locus_id = f'{f[0]}:{start}-{end}-{motif}'

        if start < lo: continue
        if start > hi: break

        ref_seq = fasta.fetch(f[0], start, end)
        yield (start, end, motif, ref_seq), f + ["CATALOG"]  # add a sentinel to distinguish catalog records from sample records


def remap_gt(gt, amap):
    """Remap GT alleles according to amap, which maps old allele indices to new merged ones."""
    parts = GT_SPLIT.split(gt)
    for i in range(0, len(parts), 2):
        a = parts[i]
        if a not in (".", "0", ""):
            parts[i] = str(amap[int(a)])
    return "".join(parts)


def count_alleles(gt, alleles, counter, length_based):
    """Count alleles in a GT field, updating counter. If length_based, count by allele length."""
    parts = GT_SPLIT.split(gt)
    an_value = 0
    for i in range(0, len(parts), 2):
        a = parts[i]
        if a not in (".", ""):
            an_value += 1
            allele = alleles[int(a)]
            if length_based:
                counter[allele_len(allele)].update([allele])
            else:
                counter.update([allele])
    return an_value


def allele_len(allele):
    if allele == "<DEL>": return 0
    else: return len(allele)


def consensus(seqs, min_freq=0.0, no_call="N", return_freqs=False):
    """
    Majority-rule consensus of equal-length DNA sequences.
    Positions where several bases tie for the highest count get the
    IUPAC ambiguity code covering the tied bases (e.g. A/G -> R).

    :param seqs:         list of equal-length strings
    :param min_freq:     minimum frequency of the top base(s) among counted bases
                         (A/C/G/T only) required to make a call; else `no_call`
    :param no_call:      character emitted for uncallable positions
    :param return_freqs: also return the per-position frequency of the top base(s)
    """
    # bitmask: A=1, C=2, G=4, T=8  ->  IUPAC code (index 0 = nothing counted)
    _IUPAC = np.frombuffer(b"-ACMGRSVTWYHKDBN", dtype=np.uint8)
    seqs = [s.upper() for s in seqs]
    L = len(seqs[0])
    if any(len(s) != L for s in seqs):
        raise ValueError("All sequences must have the same length")

    arr = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), L)

    # (4, L) counts for A, C, G, T
    counts = np.stack([(arr == ord(b)).sum(axis=0) for b in "ACGT"])

    total = counts.sum(axis=0)
    top   = counts.max(axis=0)
    freq  = np.divide(top, total, out=np.zeros(L), where=total > 0)

    # every base tied for the top count (and count > 0) sets its bit
    tied = (counts == top) & (top > 0)
    mask = (tied * np.array([1, 2, 4, 8])[:, None]).sum(axis=0)

    out = _IUPAC[mask].copy()
    out[(total == 0) | (freq < min_freq)] = ord(no_call)
    cons = out.tobytes().decode("ascii")

    return (cons, freq) if return_freqs else cons


def tamatr(args, progress=None):

    cid, catalog, ref_file, segments, keys, tmpdir, length_based, gvcf = args
    with PysamWarningCapture(os.devnull):
        tbx   = pysam.TabixFile(catalog)
        fasta = pysam.FastaFile(ref_file)

    n = len(_H)
    missing_str = ":".join("./." if k == "GT" else "." for k in keys)
    fmt_cache = {}
    out_path = os.path.join(tmpdir, f"chunk_{cid:06d}.part.gz")
    buf = []
    processed = reported = 0

    with pysam.libcbgzf.BGZFile(out_path, "wb") as out:
        for segment in segments:
            contig, lo, hi = segment
            lo = lo[0]
            hi = hi[0]
            iters = [catalog_iter(tbx, contig, lo, hi, fasta)] + [vcf_iter(h, contig, lo, hi) for h in _H]
            heap = []
            for i, it in enumerate(iters):
                nxt = next(it, None)
                if nxt:
                    heap.append((nxt[0], i, nxt[1]))
            heapq.heapify(heap)

            while heap:
                key   = heap[0][0]
                group = []
                locus = None
                while heap and heap[0][0] == key:
                    _, i, f = heapq.heappop(heap)
                    if f[-1] == "CATALOG":
                        locus = f
                        processed += 1
                    else: group.append((i, f))
                    nxt = next(iters[i], None)
                    if nxt:
                        heapq.heappush(heap, (nxt[0], i, nxt[1]))

                first = None
                alts  = []
                cols  = [missing_str] * n
                ref_allele = None
                filter = "PASS"
                if len(group) > 0:
                    first = group[0][1]
                    alts  = set()
                    for _, f in group:
                        if ref_allele is None and f[3] != ".": ref_allele = f[3]
                        if f[4] != ".":
                            alts.update(f[4].split(","))
                    alts       = sorted(alts, key=lambda s: (allele_len(s), s))
                    alt_counts = {}
                    gt_values  = {}
                    an_value   = 0
                    if length_based:
                        alens = sorted(set(allele_len(a) for a in alts))
                        ref_len = len(first[3])
                        if ref_len in alens: alens.remove(ref_len)
                        gt_values = {a: j + 1 for j, a in enumerate(alens)}  # remap GT to the shortest ALT alleles
                        gt_values[ref_len] = 0
                        for x in gt_values: alt_counts[x] = Counter()
                    else:
                        gt_values  = {a: j + 1 for j, a in enumerate(alts)}
                        alt_counts = Counter()

                    cols = [missing_str] * n
                    for i, f in group:
                        format    = f[8]
                        sel_keys = fmt_cache.get(format)
                        if sel_keys is None:
                            fmt_keys = format.split(":")
                            sel_keys = [fmt_keys.index(k) if k in fmt_keys else -1 for k in keys]
                            fmt_cache[format] = sel_keys
                        sample   = f[9].rstrip("\n").split(":")
                        loc_alts = f[4].split(",") if f[4] != "." else []
                        amap = {}
                        if length_based:
                            amap = {j + 1: gt_values[allele_len(a)] for j, a in enumerate(loc_alts)}
                        else: amap = {j + 1: gt_values[a] for j, a in enumerate(loc_alts)}
                        row = []
                        for k, s in zip(keys, sel_keys):
                            v = sample[s] if 0 <= s < len(sample) else "."
                            if k == "GT":
                                an_value += count_alleles(v, [ref_allele] + loc_alts, alt_counts, length_based)
                                v = remap_gt(v, amap)
                            row.append(v)
                        cols[i-1] = ":".join(row)
                    if length_based:
                        new_alts = [None] * (len(gt_values) - 1)
                        for alen in gt_values:
                            if alen == len(ref_allele): continue
                            consensus_seq = '<DEL>' if alen == 0 else consensus(list(alt_counts[alen].elements()))
                            new_alts[gt_values[alen] - 1] = consensus_seq
                        alts = new_alts
                        allele_counts = [sum(alt_counts[allele_len(a)].values()) for a in alts]
                    else:
                        allele_counts = [alt_counts[a] for a in alts]

                    info = [field for field in first[7].split(";")
                            if field not in ("", ".") and not field.startswith(("AC=", "AN="))]
                    info.append(f'AN={an_value}')
                    if allele_counts:
                        info.append('AC=' + ','.join(map(str, allele_counts)))
                    alts = ','.join(alts) if alts else "."
                    buf.append( "\t".join([first[0], first[1], first[2], first[3], alts, ".", filter, ";".join(info), ":".join(keys), "\t".join(cols)]))

                elif len(group) == 0:
                    if gvcf:
                        ref_seq = key[3]
                        info = f'AN=0;MOTIF={key[2]};START={key[0]};END={key[1]};ID=.;REFCN={(key[1]-key[0])//len(key[2])}'
                        filter = "FAIL"
                        buf.append( "\t".join([locus[0], str(int(locus[1])+1), '.', ref_seq, '.', '.', filter, info, ":".join(keys), "\t".join(cols)]))

                if len(buf) >= FLUSH_EVERY:
                    out.write("\n".join(buf).encode())
                    out.write("\n".encode())
                    buf.clear()
                if progress is not None and processed - reported >= PROGRESS_BATCH:
                    progress[cid] = reported = processed
        if buf:
            out.write("\n".join(buf).encode())
            out.write("\n".encode())
            buf.clear()

    tbx.close()
    fasta.close()
    if progress is not None:
        progress[cid] = processed
    return cid, out_path


def splitfile_threads(regions, contigs, threads):
    """
    split the input region file into per-thread chunks for parallel processing.

    :param tbx:        pysam Tabixfile object
    :param contigs:    list of contigs to process
    :param threads:    number of parallel threads
    :return:           list of region chunk tuples, one per thread
    """

    if threads < 1:
        raise ValueError('threads must be at least 1')

    with PysamWarningCapture(os.devnull), pysam.TabixFile(regions) as tbx:
        total_loci = sum(1 for contig in contigs for _ in tbx.fetch(contig))
        split_size = max(1, (total_loci + threads - 1) // threads)
        fetcher, cur_chunk = [], []
        line_count = 0

        for contig in contigs:
            start_coord = None
            last_start = max_end = None
            for row in tbx.fetch(contig):
                fields = row.split('\t')
                start, end = int(fields[1]), int(fields[2])
                # Keep overlapping intervals together; inspect each boundary row once.
                if (start_coord is not None and len(fetcher) < threads - 1
                        and line_count >= split_size and start > max_end):
                    cur_chunk.append([contig, start_coord, (last_start, max_end)])
                    fetcher.append(tuple(cur_chunk))
                    cur_chunk = []
                    line_count = 0
                    start_coord = None
                if start_coord is None:
                    start_coord = (start, end)
                    max_end = end
                last_start = start
                max_end = max(max_end, end)
                line_count += 1

            if start_coord is not None:
                cur_chunk.append([contig, start_coord, (last_start, max_end)])
                if len(fetcher) < threads - 1 and line_count >= split_size:
                    fetcher.append(tuple(cur_chunk))
                    cur_chunk = []
                    line_count = 0

        if cur_chunk:
            fetcher.append(tuple(cur_chunk))
        fetcher.extend([()] * (threads - len(fetcher)))
    return fetcher, total_loci


def parse_list_option(values):
    """Accept space-separated values, comma-separated values, or both."""
    if isinstance(values, str):
        values = [values]
    return list(dict.fromkeys(item.strip() for value in (values or [])
                              for item in value.split(',') if item.strip()))


def merge_chunks(jobs, paths, total_loci):
    if not jobs:
        return {}

    context     = get_context()
    # Each task owns one slot. A killed worker cannot leave the progress reader waiting on a lock.
    opened      = context.Array('i', [-1] * len(jobs), lock=False) # give the number of file opened in this chunk
    processed   = context.Array('q', len(jobs), lock=False)
    interactive = sys.stderr.isatty()

    start       = monotonic()
    last_report = start - PROGRESS_INTERVAL
    last_ready  = 0
    results     = {}

    with ExitStack() as resources:
        if interactive:
            inputs_bar = resources.enter_context(tqdm(total=len(jobs) * len(paths), desc='Opening VCF indexes', unit='index'))
            loci_bar   = resources.enter_context(tqdm(total=total_loci, desc='Merging loci', unit='locus'))
        executor = resources.enter_context(ProcessPoolExecutor(
            max_workers=len(jobs), mp_context=context, initializer=init_worker,
            initargs=(paths, opened, processed),
        ))
        try:
            pending = {executor.submit(merge_chunk, job) for job in jobs}
            while True:
                now    = monotonic()
                counts = opened[:]
                ready  = counts.count(len(paths))
                done_loci = sum(processed[:])
                completed = len(results)
                startup = f'Chunks ready {ready}/{len(jobs)}'
                opening = [(count, cid) for cid, count in enumerate(counts) if 0 <= count < len(paths)]
                if opening:
                    count, cid = min(opening)
                    startup += f' | Chunk {cid + 1} opened {count}/{len(paths)} indexes, opening {paths[count]}'
                elif ready == 0:
                    startup += ' | Waiting for workers to start'

                percent = 100 * done_loci / total_loci if total_loci else 100
                status = f'{done_loci:,}/{total_loci:,} ({percent:.1f}%) | Chunks complete {completed}/{len(jobs)}'
                if interactive:
                    inputs_bar.set_postfix_str(startup, refresh=False)
                    inputs_bar.update(sum(max(count, 0) for count in counts) - inputs_bar.n)
                    inputs_bar.refresh()
                    loci_bar.set_postfix_str(f'Chunks complete {completed}/{len(jobs)}', refresh=False)
                    loci_bar.update(done_loci - loci_bar.n)
                    loci_bar.refresh()
                elif (now - last_report >= PROGRESS_INTERVAL or not pending
                      or (last_ready == 0 < ready) or (last_ready < ready == len(jobs))):
                    elapsed = timedelta(seconds=int(now - start))
                    if ready < len(jobs) or last_ready < len(jobs):
                        print(f'[{elapsed}] Opening VCF indexes | {startup}', file=sys.stderr, flush=True)
                    if ready or not pending:
                        print(f'[{elapsed}] Merging loci | {status}', file=sys.stderr, flush=True)
                    last_report = now
                last_ready = ready
                if not pending:
                    return results

                done, pending = wait(pending, timeout=1, return_when=FIRST_COMPLETED)
                for future in done:
                    cid, part = future.result()
                    results[cid] = part
        except BaseException:
            # Stop peers immediately, including workers still opening input files.
            for process in list((executor._processes or {}).values()):
                process.terminate()
            executor.shutdown(wait=False, cancel_futures=True)
            raise


def run_merge(args):
    
    paths = list(args.vcfs or [])
    if not paths: sys.exit("Input VCFs are not provided!")

    keys = ["GT"] + [key for key in parse_list_option(args.format_keys) if key != "GT"]

    catalog = args.regions
    fasta   = args.fasta
    gvcf    = args.gvcf

    hdr0 = None
    contigs, seen, samples = [], set(), []
    for p in paths:
        h, cs = read_header(p)
        if hdr0 is None: hdr0 = h
        samples.append(sample_name(h))
        for c in cs:
            if c not in seen:
                seen.add(c)
                contigs.append(c)
    if args.contigs:
        contigs = parse_list_option(args.contigs)
    tabix_check(catalog, contigs)
    if len(set(samples)) != len(samples):
        sys.exit("Error: Duplicate sample names among inputs")

    avail  = {l.split("ID=")[1].split(",")[0]: l for l in hdr0 if l.startswith("##FORMAT=<ID=")}
    header = [l.rstrip("\n") for l in hdr0
              if l.startswith("##") and not l.startswith("##FORMAT")
              and not l.startswith(("##bcftools", "##source=", "##INFO=<ID=AC,", "##INFO=<ID=AN,"))]
    header.extend([
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in called genotypes for each ALT allele, in ALT order">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Number of alleles in called genotypes">',
    ])
    header += [avail[k].rstrip("\n") for k in keys if k in avail]
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples))

    fetcher, total_loci = splitfile_threads(catalog, contigs, args.threads)
    fetcher = [segments for segments in fetcher if segments]
    chunk_size = -(-total_loci // len(fetcher)) if fetcher else 0

    print(f"Reference loci: {total_loci}; workers: {len(fetcher)}; "
          f"chunks: {len(fetcher)} (~{chunk_size} loci per chunk)", file=sys.stderr)

    tmpdir = tempfile.mkdtemp(prefix="trmerge_", dir=os.path.dirname(os.path.abspath(args.out)))
    try:
        jobs = [(i, catalog, fasta, segs, keys, tmpdir, args.length_based, gvcf) for i, segs in enumerate(fetcher)]
        try:
            results = merge_chunks(jobs, paths, total_loci)
        except BrokenProcessPool as error:
            sys.exit(f'Merge worker exited unexpectedly: {error}')
        except (OSError, ValueError, RuntimeError) as error:
            sys.exit(f'Merge failed: {error}')

        if not args.out.endswith("gz"):
            args.out += ".gz"

        print(f'Writing merged VCF from {len(fetcher)} chunks', file=sys.stderr, flush=True)
        with pysam.libcbgzf.BGZFile(args.out, "wb") as out:
            out.write(("\n".join(header) + "\n").encode())
        with open(args.out, "ab") as out:
            for i in range(len(fetcher)):  # chunk order == contig/position order
                with open(results[i], "rb") as part:
                    shutil.copyfileobj(part, out)
        print('Indexing merged VCF', file=sys.stderr, flush=True)
        pysam.tabix_index(args.out, preset="vcf", force=True)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    print(f"Merged {len(paths)} samples -> {args.out}", file=sys.stderr)
