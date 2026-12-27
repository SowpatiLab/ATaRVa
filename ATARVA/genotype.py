import argparse
import sys
import os
import shutil
import timeit as ti
from copy import copy
from decimal import Decimal
from math import isfinite
from pathlib import Path
import multiprocessing as mp
from multiprocessing import Pool
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from concurrent.futures.process import BrokenProcessPool
from tqdm import tqdm
import psutil
import pysam

from ATARVA.alignment_memory import ASSUMED_WORKER_BYTES, BYTES_PER_GB, PoaMemoryBudget, set_worker_poa_budget
from ATARVA.readers       import fasta_check, bam_check, tabix_check
from ATARVA.version       import __version__
from ATARVA.baseline      import Cooper, init_shared_progress
from ATARVA.debug_log     import finish_debug_log
from ATARVA.readers       import check_alnfile
from ATARVA.vcf_writer    import set_info_mp_cutoff
from ATARVA.length_model  import prepare_model
from ATARVA.genotype_utils import contig_ploidy

# --- Constants ---
FORMAT_MAP = {
    'cram': 'rc',
    'sam' : 'r',
    'bam' : 'rb'
}

MIN_POA_BYTES        = BYTES_PER_GB
DEFAULT_MAX_READS    = 100
DEFAULT_AMPMAX_READS = 5000
DEFAULT_FLANK        = 10
DEFAULT_HP_LOCI      = 10_000
MIN_HP_LOCI          = 1_000
PROGRESS_POLL        = 0.5   # seconds between progress-bar refreshes in multi-thread mode


def hp_loci_count(value):
    """Parse --hp-model-loci."""
    try:
        count = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f'{value!r} is not a whole number')
    if count < MIN_HP_LOCI:
        raise argparse.ArgumentTypeError(f'must be at least {MIN_HP_LOCI}')
    return count


def genotype_parser(subparsers):
    """Argument parser for the genotype sub-command of ATaRVa"""

    parser = subparsers.add_parser(
        "genotype",
        help        = "tandem repeat genotyper for long read data",
        description = "Tandem Repeat Genotyper"
    )
    parser._action_groups.pop()

    req = parser.add_argument_group('Required arguments')
    req.add_argument('-f', '--fasta',   required=True, metavar='<FILE>', help='input reference fasta file')
    req.add_argument('-b', '--bam',     required=True, metavar='<FILE>', nargs='+',
                     help='coordinate-sorted, indexed alignment files [BAM | CRAM]; convert SAM first')
    req.add_argument('-r', '--regions', required=True, metavar='<FILE>',
                     help='bgzipped + tabix-indexed regions file. '
                          'Prepare: sort with bedtools → bgzip → tabix index')

    opt = parser.add_argument_group('Optional arguments')

    # Input / Output
    opt.add_argument('-o', '--vcf',      metavar='<FILE>', default='',    help='output VCF filename; with multiple samples, create a directory (use the filename stem if a suffix is given) [default: {input_bam_stem}.vcf in the working directory]')
    opt.add_argument('--aln-format',     metavar='<STR>',  default='bam', help='alignment format [bam | cram] [default: bam]; convert SAM to indexed BAM first')
    opt.add_argument('--contigs',        nargs='+',        help='contigs to genotype e.g. chr1 chr12 [default: all]')
    opt.add_argument('--karyotype',      metavar='<STR>',  nargs='+', help='one XX or XY per BAM in --bam order (case-insensitive) [default: all XX]')

    # Read filtering
    opt.add_argument('--map-qual',       metavar='<INT>',   type=int,   default=5,    help='minimum mapping quality [default: 5]')
    opt.add_argument('--min-reads',      metavar='<INT>',   type=int,   default=10,   help='minimum read coverage at a locus [default: 10]')
    opt.add_argument('--max-reads',      metavar='<INT>',   type=int,   default=None, help='maximum reads per locus [default: 100; 5000 for amplicon mode]')
    opt.add_argument('--flank',          metavar='<INT>',   type=int,   default=None, help='flank length (bp) to search for insertions [default: 10]')
    opt.add_argument('--use-softclip',   action='store_true', help='use softclip information [default: False]')

    # SNP phasing
    opt.add_argument('--snp-dist',       metavar='<INT>',   type=int,   default=3000, help='SNPs within this distance from the repeat are used for the first phasing attempt [default: 3000]')
    opt.add_argument('--snp-dist-max',   metavar='<INT>',   type=int,   default=8000, help='if the first attempt fails, phasing is retried with SNPs within this wider distance (0 = no retry) [default: 8000]')
    opt.add_argument('--snp-count',      metavar='<INT>',   type=int,   default=3,    help='number of SNPs for phasing [default: 3]')
    opt.add_argument('--snp-qual',       metavar='<INT>',   type=int,   default=20,   help='min base quality at SNP position [default: 20]')
    opt.add_argument('--phased-frac',    metavar='<FLOAT>', type=float, default=0.6,  help='min fraction  of total spanning reads that are phased [default: 0.6]')
    opt.add_argument('--cluster-frac',   metavar='<FLOAT>', type=float, default=0.2,  help='minimum fraction of spanning reads supporting each cluster [default: 0.2]')
    opt.add_argument('--hp-stutter-frac', metavar='<FLOAT>', type=float, default=0.30, help='homopolymers, length-based calls: a second allele 1 bp from the main one needs at least this fraction of the clustered reads, else it is treated as stutter (0 = off) [default: 0.30]')
    opt.add_argument('--stutter-frac',   metavar='<FLOAT>', type=float, default=0.25, help='other motifs, length-based calls: a second allele 1 bp or one repeat unit from the main one needs at least this fraction of the clustered reads, else it is treated as stutter (0 = off) [default: 0.25]')
    opt.add_argument('--hp-model',       metavar='<STR>',   choices=('auto', 'off'), default='auto', help='homopolymer length errors [auto | off]: auto learns them from the sample before genotyping; off skips this step [default: auto]')
    opt.add_argument('--hp-model-loci',  metavar='<INT>',   type=hp_loci_count, default=DEFAULT_HP_LOCI, help=f'number of reference homopolymers to learn from with --hp-model auto (at least {MIN_HP_LOCI}) [default: {DEFAULT_HP_LOCI}]')
    opt.add_argument('--haplotag',       metavar='<STR>',               default=None, help='haplotag for phasing e.g. HP [default: None]')

    # Methylation
    opt.add_argument('--meth-prob',      metavar='<FLOAT>',  type=float, default=0.5, help='min methylation probability [default: 0.5]')
    opt.add_argument('--methviz',        action='store_true', help='write methylation-encoded sequence to VCF [default: False]')

    # Modes
    opt.add_argument('--decompose',      action='store_true', help='write motif-decomposed sequence to VCF')
    opt.add_argument('--amplicon',       action='store_true', help="genotype mode for target-amplified high depth sequencing of pathogenic regions. This mode"
                                                                   " first uses KDE modeling for genotyping [default: False]")
    
    # Misc
    opt.add_argument('-t',   '--threads',      metavar='<INT>',     type=int, default=1, help='number of worker processes [default: 1]')
    opt.add_argument('--mem',                  metavar='<GB>',      type=float,          help=(
        'Total RAM allocated to this job in decimal GB. Leave room for the OS and stay within any job limit. '
        'Minimum: 0.48 GB per thread + 1 GB for POA. Example: --threads 8 --mem 12 leaves 8.16 GB for POA. '
        'For 50 equal-length reads per allele, POA budgets of 1, 4 and 9 GB support full alignment of about '
        '1, 2 and 3 kb per read, respectively. For longer alleles, ATaRVa may use a subset of reads or majority consensus, '
        'which can reduce accuracy. [default: 8 GiB per-allele POA cutoff]'))
    opt.add_argument('-log', '--debug-mode',   action='store_true', default=False, help='write locus diagnostics to <output_stem>_debug.log.gz and allele-length histograms to the VCF')
    opt.add_argument('--detailed',       action='store_true', default=False, help='write per-read allele, methylation, and strand information to <output_stem>_reads.tsv.gz')
    opt.add_argument('--strict',         action='store_true', help='retain catalog boundaries; set FV=1 when a flanking insertion would extend the allele [default: False]')
    opt.add_argument('--gvcf',           action='store_true', help="gvcf mode: write gVCF output. Include all loci from the reference catalog in the VCF. [Default: False]")

    # Version
    opt.add_argument('-v',   '--version',      action='version',    version=f'ATaRVa version {__version__}')

    if len(sys.argv) == 2 and sys.argv[1] == 'genotype':
        parser.print_help()
        sys.exit()

    parser.set_defaults(func=genotype_run)


def parse_karyotypes(values, sample_count):
    """Return one XY flag per input alignment, defaulting to XX."""
    if values is None:
        return [False] * sample_count
    if len(values) != sample_count:
        sys.exit(f'Error: --karyotype requires one value per --bam input '
                 f'(expected {sample_count}, received {len(values)}).')

    flags = []
    for index, value in enumerate(values, start=1):
        label = value.upper()
        if label not in ('XX', 'XY'):
            sys.exit(f'Error: invalid --karyotype {value!r} for sample {index}. Expected XX or XY.')
        flags.append(label == 'XY')
    return flags


def count_loci(tbx, contigs):
    """Count loci on the contigs selected for this sample."""
    total_loci = 0
    for contig in contigs:
        total_loci += sum(1 for _ in tbx.fetch(contig))
    return total_loci


def splitregions_density(tbx, contigs, total_loci, threads, read_size, flank):
    """
    Split catalog loci into ordered worker chunks, omitting large empty gaps.

    :param tbx:        pysam Tabixfile object
    :param contigs:    list of contigs to process
    :param total_loci: total number of loci across all contigs
    :param threads:    number of parallel threads
    :return:           exactly one chunk tuple per thread, padded with empty tuples
                       when loci cannot be split safely. Each range contains
                       [chrom, first locus coordinates, (last locus start, maximum end)].
    """

    if threads < 1:
        raise ValueError('threads must be at least 1')

    gap = max(3 * (read_size or 0), 100000)
    split_size  = max(1, (total_loci + threads - 1) // threads)
    fetcher     = []
    line_count  = 0
    cur_chunk   = []

    for contig in contigs:
        start_coord     = None
        prev_start      = None
        max_end         = None

        for row in tbx.fetch(contig):
            fields = row.split('\t')
            start, end = int(fields[1]), int(fields[2])

            if start_coord is not None:
                split_worker = ( len(fetcher) < threads - 1 and line_count >= split_size
                                and start > max_end + flank)
                # Close the previous range once, even when both boundaries coincide.
                if start - max_end > gap or split_worker:
                    cur_chunk.append([contig, start_coord, (prev_start, max_end)])
                    start_coord = None
                    max_end     = None
                if split_worker:
                    fetcher.append(tuple(cur_chunk))
                    cur_chunk = []
                    line_count = 0

            if start_coord is None:
                start_coord = (start, end)
            prev_start = start
            max_end    = end if max_end is None else max(max_end, end)
            # The boundary row belongs to the new range and worker, if any.
            line_count += 1

        if start_coord is not None:
            cur_chunk.append([contig, start_coord, (prev_start, max_end)])
            if len(fetcher) < threads - 1 and line_count >= split_size:
                fetcher.append(tuple(cur_chunk))
                cur_chunk = []
                line_count = 0

    if cur_chunk:
        fetcher.append(tuple(cur_chunk))
    fetcher.extend([()] * (threads - len(fetcher)))
    return fetcher


def worker_init(bam_file, region_ranges, args, out_file, sample_idx, thread_idx):
    """
    Initialise and run a Cooper genotyping worker for a thread.

    :param bam_file:      path to the alignment file
    :param region_ranges: list of regions for this thread
    :param args:          parsed command-line arguments
    :param out_file:      output file path
    :param sample_idx:    sample index
    :param thread_idx:    thread index
    """
    worker = Cooper(bam_file, region_ranges, args, out_file, sample_idx, thread_idx)
    if worker.logger is not None:
        return worker.logger.counts


def resolve_output_path(vcf_arg):
    """
    Resolve and normalise the output file path from --vcf argument.
    :param vcf_arg: raw --vcf argument value
    :return: resolved base output path (no extension)
    """
    if not vcf_arg:
        return ''
    path = vcf_arg.rstrip('/')
    if path.endswith('.vcf'):
        path = path[:-4]
    return path


def sample_stem(bam_path: str) -> str:
    """Extract sample name stem from BAM file path."""
    return Path(bam_path).stem


def resolve_output_directory(vcf_arg):
    """Create an output directory, using a supplied filename's stem as its name."""
    argument = str(vcf_arg or '.')
    path = Path(argument)
    if not path.is_dir() and (path.is_file() or (path.suffix and not argument.endswith('/'))):
        path = path.with_name(path.stem)
    path.mkdir(parents=True, exist_ok=True)
    return path



def concat_thread_outputs(base_path, n_threads, detailed=False):
    """
    Concatenate per-thread VCF and read report outputs.

    :param base_path: base output path (no extension)
    :param n_threads: total number of threads
    :param detailed:  whether to also concatenate gzipped read reports
    """
    parent   = Path(base_path).parent
    stem     = Path(base_path).name
    hidden   = parent / f'.{stem}'              # hidden prefix for thread files

    # --- VCF concatenation ---
    print('\nConcatenating worker outputs...', file=sys.stderr)
    with open(f'{base_path}.vcf', 'a') as out_vcf:
        for tidx in range(1, n_threads):
            thread_vcf = f'{hidden}_thread_{tidx}.vcf'
            with open(thread_vcf) as fh:
                for line in fh:
                    print(*line.strip().split('\t'), file=out_vcf, sep='\t')
            os.remove(thread_vcf)
    print('Concatenation complete.', file=sys.stderr)

    #--- read-level info concatenation ---
    if detailed:
        # Concatenated gzip members decompress as one TSV. Only worker 0 writes the header.
        with open(f'{base_path}_reads.tsv.gz', 'ab') as rr_fh:
            for tidx in range(1, n_threads):
                thread_rr = f'{hidden}_reads_{tidx}.tsv.gz'
                with open(thread_rr, 'rb') as fh:
                    shutil.copyfileobj(fh, rr_fh)
                os.remove(thread_rr)

def genotype_run(args) -> None:
    """
    Main entry point for the ATaRVa genotyping workflow.

    :param args: parsed command-line arguments
    """
    start_time = ti.default_timer()

    mem_gb = getattr(args, 'mem', None)
    if mem_gb is not None and (not isfinite(mem_gb) or mem_gb <= 0):
        sys.exit('Error: --mem requires a positive, finite number of GB.')
    memory_limit = int(Decimal(str(mem_gb)) * BYTES_PER_GB) if mem_gb is not None else None

    if memory_limit is not None:
        overhead = ASSUMED_WORKER_BYTES * args.threads
        if memory_limit - overhead < MIN_POA_BYTES:
            try:
                available = f'{psutil.virtual_memory().available / BYTES_PER_GB:.2f} GB'
            except (OSError, NotImplementedError):
                available = 'unknown'
            minimum = (overhead + MIN_POA_BYTES) / BYTES_PER_GB
            sys.exit(
                f'Error: POA budget must be at least 1 GB after reserving 480 MB per worker.\n'
                f'With --threads {args.threads}, increase --mem from {mem_gb} to at least {minimum:.2f} GB '
                f'or reduce the worker count.\nAvailable RAM on this machine: {available}.'
            )

    args.karyotype = parse_karyotypes(args.karyotype, len(args.bam))
    # --- file validation ---
    fasta_check(args.fasta)
    tabix_check(args.regions, args.contigs)

    args.aln_format = FORMAT_MAP.get(args.aln_format, 'rb')

    for bam in args.bam:
        bam_check(bam, args.aln_format, args.fasta)

    sample_names = [sample_stem(bam) for bam in args.bam]
    seen_samples = set()
    for name in sample_names:
        if name in seen_samples:
            sys.exit(f'Error: duplicate sample name {name!r}; rename input alignments to have distinct filename stems.')
        seen_samples.add(name)

    # --- VCF output setup ---
    set_info_mp_cutoff(args.meth_prob)

    output_dir = None
    if len(args.bam) > 1 or args.vcf.endswith('/') or (args.vcf and Path(args.vcf).is_dir()):
        try:
            output_dir = resolve_output_directory(args.vcf)
        except OSError as error:
            print(f'Error: cannot create output directory: {error}', file=sys.stderr)
            sys.exit(1)
    base_output = resolve_output_path(args.vcf) if output_dir is None else str(output_dir)

    # --- tabix region processing ---
    if not args.contigs:
        tbx = pysam.Tabixfile(args.regions)
        args.contigs = sorted(tbx.contigs)
        tbx.close()
    else:
        args.contigs = sorted(args.contigs)

    # --- mode defaults ---
    if args.max_reads is None:
        if args.amplicon:
            args.max_reads = DEFAULT_AMPMAX_READS
        else:
            args.max_reads = DEFAULT_MAX_READS
    if args.flank     is None: args.flank     = DEFAULT_FLANK

    # Log effective defaults, using user-facing format and karyotype names.
    for arg, value in vars(args).items():
        if arg in ('func', 'help', 'command'):
            continue
        if arg == 'aln_format':
            value = next((name for name, mode in FORMAT_MAP.items() if mode == value), value)
        elif arg == 'karyotype':
            value = ['XY' if haploid else 'XX' for haploid in value]
        print(arg, value, file=sys.stderr)

    if output_dir is not None:
        print(f'Output directory: {output_dir}', file=sys.stderr)

    # --- per-sample processing ---
    for sample_idx, bam_file in enumerate(args.bam):
        sample_name = sample_stem(bam_file)
        print(f'Processing sample: {sample_name}\n', file=sys.stderr)

        is_xy = args.karyotype[sample_idx]
        sample_args = copy(args)
        sample_args.contigs = [contig for contig in args.contigs if contig_ploidy(contig, is_xy) > 0]
        skipped = sorted(set(args.contigs) - set(sample_args.contigs))
        if skipped:
            print(f'Skipping chromosome Y contigs for XX sample {sample_name} ({", ".join(skipped)})', file=sys.stderr)

        with pysam.TabixFile(args.regions) as tbx:
            total_loci = count_loci(tbx, sample_args.contigs)
            threads = args.threads if total_loci >= args.threads else 1
            sample_args.threads = threads
            avg_read = check_alnfile(bam_file, sample_args) if total_loci else 0
            fetcher = splitregions_density(tbx, sample_args.contigs, total_loci, threads, avg_read, sample_args.flank)

        sample_args.hp_rates, sample_args.hp_header = prepare_model(bam_file, sample_args)

        poa_budget = PoaMemoryBudget(memory_limit, workers=threads) if memory_limit is not None else None

        # resolve per-sample output path
        if output_dir is not None:
            out_file = str(output_dir / sample_name)
        else:
            out_file = base_output or sample_name

        # --- multithreaded ---
        if threads > 1:
            all_success = True
            errors      = []
            worker_counts = [None] * threads

            progress    = mp.Value('q', 0)               # loci finished across all workers (shared counter)
            alignment_lock = mp.Lock()

            with tqdm(total=total_loci, desc='Processing', ascii='_>', ncols=75,
                      bar_format='{l_bar}{bar}{n_fmt}/{total_fmt}') as pbar:

                def show_progress():
                    pbar.n = progress.value
                    pbar.refresh()

                def on_error(e):
                    nonlocal all_success
                    all_success = False
                    errors.append(str(e))
                    print(f'Worker failed: {e}', file=sys.stderr)

                with ProcessPoolExecutor(max_workers=threads, initializer=init_shared_progress,
                                         initargs=(progress, alignment_lock, poa_budget)) as ex:
                    futures = {
                        ex.submit(worker_init, bam_file, fetcher[i], sample_args, out_file, sample_idx, i): i
                        for i in range(threads)
                    }
                    pending = set(futures)

                    # ── refresh the bar from the shared counter; verify threads as they finish;
                    #    stop everything on the first failure ──
                    while pending and all_success:
                        done, pending = wait(pending, timeout=PROGRESS_POLL, return_when=FIRST_COMPLETED)
                        show_progress()
                        for f in done:
                            i = futures[f]
                            try:
                                worker_counts[i] = f.result()    # raises if the worker failed
                            except BrokenProcessPool:
                                all_success = False
                                errors.append(f'Worker {i}: process exited unexpectedly')
                                break
                            except BaseException as e:           # includes MemoryError and KeyboardInterrupt
                                all_success = False
                                errors.append(f'Worker {i}: {e!r}')
                                on_error(e)
                                break
                    show_progress()

                    if not all_success:                      # kill the surviving workers right away
                        for p in list((ex._processes or {}).values()):
                            p.terminate()
                        ex.shutdown(wait=False, cancel_futures=True)

                if not all_success:
                    for msg in errors:
                        print(msg, file=sys.stderr)
                    sys.exit(1) 

            # ── only concat if all threads succeeded ─────────────────────────
            if all_success:
                concat_thread_outputs(out_file, threads, detailed=args.detailed)
            else:
                print(f'Skipping concat — {len(errors)} worker error(s):',
                    file=sys.stderr)
                for err in errors:
                    print(f'  ✗ {err}', file=sys.stderr)
                sys.exit(1)

        # --- single threaded ---
        else:
            previous_budget = set_worker_poa_budget(poa_budget)
            try:
                worker_counts = [worker_init(bam_file, fetcher[0], sample_args, out_file, sample_idx, 0)]
            finally:
                set_worker_poa_budget(previous_budget)

        if args.debug_mode:
            finish_debug_log(out_file, sample_name, worker_counts)

    elapsed = ti.default_timer() - start_time
    sys.stderr.write(f'\nElapsed time: {elapsed:.2f} seconds\n')
