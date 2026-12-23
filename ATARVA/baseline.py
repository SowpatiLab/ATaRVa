import gzip
import numpy    as np
import pysam
import sys, os

from pathlib import Path
from tqdm import tqdm
from sortedcontainers import SortedList
from collections import Counter, defaultdict

from ATARVA.alignment_memory  import set_worker_alignment_lock, set_worker_poa_budget, worker_poa_budget
from ATARVA.debug_log         import DebugLog, SKIP_LABELS, debug_log_path
from ATARVA.decompose         import motif_decomposition, longest_pure_repeat
from ATARVA.structures        import ReadLocusInfo, LocusInfo, ReadInfo, LocusVariation, ExtendedRead
from ATARVA.vcf_writer        import vcf_writer, write_homozygous_call, write_heterozygous_call, write_fail_call
from ATARVA.vcf_writer        import write_uncovered_call
from ATARVA.operation_utils   import clean_eqsign_readseq
from ATARVA.cstag_utils       import parse_cstag
from ATARVA.cigar_utils       import parse_cigar
from ATARVA.sub_operation_utils import mm_tag_extract, calculate_methylation, clamp_zero, alt_sequence
from ATARVA.locus_utils       import process_locus, break_locuskey
from ATARVA.genotype_utils    import analyse_genotype, contig_ploidy
from ATARVA.process_softclips import process_flank_stretches, check_flank
from ATARVA.flank_utils       import check_flank_order, process_flanks
from ATARVA.sa_utils          import SupplementaryAlignment, process_upstreamsa
from ATARVA.length_utils      import write_reads_report


SKIP_REASONS = {0: 'low_support', 1: 'haplogroup'}

WINDOW_SIZE      = 1000
WINDOW_THRESHOLD = 500
DROP_DISTANCE    = 30000     #  if softclip_mode else 0    # distance beyond which reads and loci are dropped from memory
SA_DROP_DISTANCE = 500000    # distance beyond which supplementary alignments are dropped from memory
NONREP_FLANK     = 30        # Minimum non-repetitive flank considered for locus processing from softclip region
SOFT_DISTANCE    = 10000
PROGRESS_BATCH   = 25        # loci per update of the shared progress counter (multi-thread mode)

_shared_progress = None      # multiprocessing.Value set in each worker by init_shared_progress


def init_shared_progress(counter, alignment_lock=None, poa_budget=None):
    """
    Worker-pool initializer: keep the parent's shared locus counter for progress reporting.

    :param counter: multiprocessing.Value('q') created by the parent process
    """
    global _shared_progress
    _shared_progress = counter
    set_worker_alignment_lock(alignment_lock)
    set_worker_poa_budget(poa_budget)


def _hidden_path(out_file):
    """Return a hidden-file-prefixed path for thread output files."""
    path = Path(out_file)
    return str(path.parent / f'.{path.name}')


class PysamWarningCapture:
    """
    Context manager to capture pysam/htslib C-level stderr warnings
    and redirect them to a log file.
    """

    def __init__(self, logfile: str):
        self.logfile    = logfile
        self.log_fd     = None
        self.old_stderr = None

    def __enter__(self):
        self.log_fd     = open(self.logfile, 'a')
        self.old_stderr = os.dup(2)                    # save original stderr fd
        os.dup2(self.log_fd.fileno(), 2)               # redirect fd 2 → log file
        return self

    def __exit__(self, *args):
        sys.stderr.flush()
        os.dup2(self.old_stderr, 2)                    # restore original stderr
        os.close(self.old_stderr)
        self.log_fd.close()


class Cooper:
    """
    Independently handles genotyping a set of regions from a single BAM file.
    """

    def __init__(self, bam_file, region_ranges, args, out_file, sample_idx, thread_idx):
        """
        initialise Cooper and run genotyping.

        :param bam_file:      path to BAM/CRAM/SAM file
        :param region_ranges: list of (chrom, first locus coordinates, (last locus start, maximum end)) tuples
        :param args:          parsed command-line arguments
        :param out_file:      output file base path
        :param sample_idx:    index of sample in BAM list
        :param thread_idx:    thread index (-1 = single-thread mode)
        """

        self.terminal_stderr = os.fdopen(os.dup(2), 'w')
        self.logfile = debug_log_path(out_file, thread_idx) if args.debug_mode else os.devnull

        # --- output paths ---
        is_primary = thread_idx in (-1, 0)
        if is_primary:
            self.outfile = f'{out_file}.vcf'
            if args.detailed: self.reads_report_file = f'{out_file}_reads.tsv.gz'
        else:
            hidden = _hidden_path(out_file)
            self.outfile = f'{hidden}_thread_{thread_idx}.vcf'
            if args.detailed: self.reads_report_file = f'{hidden}_reads_{thread_idx}.tsv.gz'

        with PysamWarningCapture(os.devnull):
            self.tbx  = pysam.Tabixfile(args.regions)
            self._tbx = pysam.Tabixfile(args.regions)
            self.bam  = pysam.AlignmentFile(bam_file, args.aln_format, reference_filename=args.fasta)
            self.ref  = pysam.FastaFile(args.fasta)

        self.args           = args
        self.sample_idx     = sample_idx
        self.thread_idx     = thread_idx
        self.karyotype      = args.karyotype[sample_idx]
        self.chrom          = None
        self.haploid        = False
        self.logger         = None
        self.supp_reads     = {}
        self.win_start      = 0
        self.win_cov        = 0
        self.sa_win_start   = 0
        self.region_itr     = None
        self.next_locus_key = None
        self.genotyped_loci = {}
        self.poa_aligner    = {}

        self.outhandle = open(self.outfile, 'w')

        if is_primary:
            vcf_writer(self.args, self.outhandle, self.bam, Path(bam_file).stem)

        # --- logging ---
        if args.debug_mode:
            self.logger = DebugLog(self.logfile)

        # --- read-level reporting ---
        if args.detailed:
            self.reads_report_handle = gzip.open(self.reads_report_file, 'wt', encoding='utf-8')
            if is_primary:
                self.reads_report_handle.write('#CHROM\tSTART\tEND\tMOTIF\tREAD_ID\tHAPLOTAG\tALLELE\tLENGTH\tDS\tMA\tMV\tSTRAND\n')

        self.disable_progress = False
        if self.args.threads > 1: self.disable_progress = True
        self.progress_pending = 0     # loci finished but not yet added to the shared counter

        # --- count loci per region ---
        self.cooper_nloci  = 0
        self.range_nloci   = []

        for region_range in region_ranges:
            chrom, first_coords, last_coords = region_range
            count = 0
            for row in self.tbx.fetch(chrom, first_coords[0], last_coords[1]):
                fields     = row.split('\t')
                row_start  = int(fields[1])
                if row_start > last_coords[0]:
                    break
                if count == 0 and row_start != first_coords[0]:
                    continue
                count += 1
            self.range_nloci.append(count)
            self.cooper_nloci += count

        # --- progress bar ---
        self.progress_bar = tqdm(
            total        = self.cooper_nloci,
            disable      = self.disable_progress,
            position     = 1 + 2*thread_idx + 1,
            desc         = 'Processing ' if args.threads == 1 else f'Processing thread {thread_idx + 1}',
            file         = self.terminal_stderr, 
            ascii        = '_>',
            ncols        = 80,
            bar_format   = '{l_bar}{bar}{n_fmt}/{total_fmt}',
            leave        = True,
            mininterval  = 1      # refresh rate that helps reduce overhead and doesn't cause stray progress bars in multi-thread mode
        )

        # --- run genotyping ---
        for cidx, region_range in enumerate(region_ranges):
            chrom = region_range[0]
            bam_stem = Path(bam_file).stem
            self._reinitialise()
            self.cooper_readmode(region_range, cidx)
        self._flush_progress()

        self.bam.close()
        self.ref.close()
        self.tbx.close()
        self._tbx.close()
        self.outhandle.close()
        if args.detailed: self.reads_report_handle.close()
        if args.debug_mode:
            self.logger.close()

    # --- progress reporting ---
    def tick_progress(self, n=1):
        """
        Record n finished loci: on the local bar (single thread) or, batched,
        on the parent's shared counter (multi-thread).
        """
        if _shared_progress is None:
            self.progress_bar.update(n)
            return
        self.progress_pending += n
        if self.progress_pending >= PROGRESS_BATCH:
            self._flush_progress()

    def _flush_progress(self):
        """Add pending finished loci to the shared counter."""
        if _shared_progress is not None and self.progress_pending:
            with _shared_progress.get_lock():
                _shared_progress.value += self.progress_pending
            self.progress_pending = 0

    # --- state management ---
    def _reinitialise(self):
        """Reset per-region tracking state."""
        self.cooper_snp_data         = {}
        self.cooper_read_data        = {}
        self.cooper_loci_data        = {}
        self.cooper_loci_info        = {}
        self.cooper_loci_ends        = []
        self.cooper_loci_keys        = []
        self.cooper_read_ends        = []
        self.cooper_read_indices     = []
        self.prev_reads              = set()
        self.cooper_sorted_snps      = SortedList()
        self.cooper_insert_positions = defaultdict(set)
        self.cooper_del_positions    = defaultdict(set)
        self.supp_reads              = {}
        self.win_start               = 0
        self.win_cov                 = 0
        self.sa_win_start            = 0
        self.region_itr              = None
        self.next_locus_key          = None
        self.genotyped_loci          = {}
        self.logged_skipped_loci     = set()
        self.locus_read_counts       = defaultdict(Counter) if self.logger is not None else None

    def read_catalog(self, chrom, start, end, start_locus, end_locus):
        """
        Yield locus keys in catalog order, from start_locus to end_locus (inclusive).

        :param chrom:       chromosome name
        :param start:       start coordinate of the region (0-based)
        :param end:         end coordinate of the region (exclusive)
        :param start_locus: (start, end) tuple of the first locus
        :param end_locus:   (last locus start, maximum locus end) tuple
        """
        start_locus = tuple(start_locus)
        started = False

        for row in self._tbx.fetch(chrom, start, end):
            fields       = row.split('\t')
            locus_start  = int(fields[1])
            locus_end    = int(fields[2])
            motif        = fields[3] if len(fields) > 3 else None
            locus_key    = f'{chrom}:{locus_start}-{locus_end}-{motif}'
            coords       = (locus_start, locus_end)

            if locus_start > end_locus[0]:
                break

            if not started and coords == start_locus:
                started = True

            if started:
                yield locus_key


    def oversized_softclip_loci(self, read, left_clip, right_clip, region_start, region_end):
        """
        Yield repeat loci from softclipped reads without adding them to the worker's active window.
        
        :param read:         pysam.AlignedSegment object
        :param left_clip:    length of left softclip
        :param right_clip:   length of right softclip
        :param region_start: start coordinate of the region (0-based)
        :param region_end:   end coordinate of the region (exclusive)
        """

        start = max(0, read.reference_start - left_clip)
        end   = read.reference_end + right_clip
        for row in self.tbx.fetch(self.chrom, start, end):
            fields = row.split('\t')
            locus_start, locus_end = int(fields[1]), int(fields[2])
            if locus_start >= region_end:
                break
            if locus_start < region_start or locus_end > region_end:
                continue
            if locus_start - self.args.flank < read.reference_start or locus_end + self.args.flank > read.reference_end:
                motif = fields[3] if len(fields) > 3 else None
                yield f'{self.chrom}:{locus_start}-{locus_end}-{motif}'


    # --- read processing ---
    def cooper_readmode(self, region_range: tuple, cidx: int):
        """
        Genotype a range of loci by streaming through reads.

        :param region_range: (chrom, first locus coordinates, (last locus start, maximum end))
        :param cidx:         index of this region in region_ranges
        """
        chrom, first_coords, last_coords = region_range
        self.region_itr     = self.read_catalog(chrom, first_coords[0], last_coords[1], first_coords, last_coords)
        self.next_locus_key = next(self.region_itr, None)
        self.chrom   = chrom
        self.haploid = contig_ploidy(chrom, self.karyotype) == 1

        region_start = first_coords[0]
        region_end   = last_coords[1]

        genotyped_count = 0
        read_index      = 0

        softclip_mode   = False
        if self.args.use_softclip or self.args.amplicon: softclip_mode = True
        max_left_rescue = DROP_DISTANCE - 1 if softclip_mode else 0
        poa_budget = worker_poa_budget()

        with PysamWarningCapture(os.devnull):   # warnings from pysam/htslib are redirected /dev/null
            for raw_read in self.bam.fetch(chrom, region_start, region_end):
                if poa_budget is not None: poa_budget.refresh()

                if raw_read.mapping_quality < self.args.map_qual or raw_read.is_secondary: # check the logic here
                    continue

                read_required = True
                if not self.args.amplicon:
                    if raw_read.reference_start > self.win_start + WINDOW_SIZE:
                        self.win_start = raw_read.reference_start
                        self.win_cov = 0
                    self.win_cov += 1
                    if self.win_cov > WINDOW_THRESHOLD:
                        read_required = False
                if not read_required: continue

                if raw_read.reference_start > self.sa_win_start + (2 * SA_DROP_DISTANCE):
                    for rname in list(self.supp_reads.keys()):
                        remove_supp = True
                        for sa_read in self.supp_reads[rname][0]:
                            if sa_read.reference_end > self.sa_win_start + SA_DROP_DISTANCE:
                                remove_supp = False
                                break
                        if remove_supp:
                            del self.supp_reads[rname]
                    self.sa_win_start = 0 if raw_read.reference_start - SA_DROP_DISTANCE < 0 else raw_read.reference_start - SA_DROP_DISTANCE

                # computed from the raw read (same values the ExtendedRead would carry), so that reads
                # which cannot be assigned any locus are never copied into an ExtendedRead
                raw_cigar      = raw_read.cigartuples
                start_softclip = end_softclip = 0
                if raw_cigar[0][0]  == 4 and softclip_mode: start_softclip = raw_cigar[0][1]
                if raw_cigar[-1][0] == 4 and softclip_mode: end_softclip   = raw_cigar[-1][1]
                oversized_clip = max(start_softclip, end_softclip) >= DROP_DISTANCE
                if oversized_clip:
                    # Keep skipped clips out of the candidate and eviction window.
                    fetch_start, fetch_end = raw_read.reference_start, raw_read.reference_end
                else:
                    fetch_start = max(0, raw_read.reference_start - start_softclip)
                    fetch_end   = raw_read.reference_end + end_softclip

                # --- flush completed loci ---
                while self.cooper_loci_ends and fetch_start - DROP_DISTANCE > self.cooper_loci_ends[0]:
                    genotyped_count  += self.locus_processor()
                    self.tick_progress()

                loci_rindices = set()
                for lk in self.cooper_loci_data: loci_rindices |= set(self.cooper_loci_data[lk].reads)
                # --- evict expired reads ---
                while self.cooper_read_ends and fetch_start - DROP_DISTANCE > self.cooper_read_ends[0]:
                    if (self.cooper_loci_ends and self.cooper_read_ends[0] > self.cooper_loci_ends[0]):
                        break
                    if self.cooper_read_indices[0] in loci_rindices: break

                    read_end = self.cooper_read_ends.pop(0)
                    rindex   = self.cooper_read_indices.pop(0)
                    if rindex in self.cooper_read_data:
                        for pos in self.cooper_read_data[rindex].snps:
                            if pos in self.cooper_snp_data:
                                self.cooper_snp_data[pos].cov -= 1
                                if self.cooper_snp_data[pos].cov == 0:
                                    del self.cooper_snp_data[pos]
                                    self.cooper_sorted_snps.remove(pos)
                        rname = self.cooper_read_data[rindex].name
                        del self.cooper_read_data[rindex]
                        if rname in self.supp_reads:
                            remove_supp = True
                            for sa_read in self.supp_reads[rname][0]:
                                if sa_read.reference_end > fetch_start - DROP_DISTANCE:
                                    remove_supp = False
                                    break
                            if remove_supp:
                                del self.supp_reads[rname]
                        if rindex in self.cooper_insert_positions:
                            del self.cooper_insert_positions[rindex]
                        self.prev_reads.discard(rindex)

                # A later read can still reach back with a soft clip below the cutoff.
                if raw_read.reference_start - max_left_rescue > region_end:
                    while self.cooper_loci_ends:
                        genotyped_count  += self.locus_processor()
                        self.tick_progress()
                    break

                # if there is a oversized softclip the read is logged along with possibly affected loci
                if oversized_clip and self.logger is not None:
                    self.logger.skip_softclip(
                        raw_read.query_name, start_softclip, end_softclip, DROP_DISTANCE,
                        self.oversized_softclip_loci(raw_read, start_softclip, end_softclip,
                                                     first_coords[0], last_coords[1]),
                    )

                # --- candidate loci: same tabix query and boundary test as the locus loop below ---
                locus_rows    = list(self.tbx.fetch(chrom, fetch_start, fetch_end))
                has_candidate = False
                for row in locus_rows:
                    fields      = row.split('\t')
                    locus_start = int(fields[1])
                    if locus_start < first_coords[0]: continue
                    if locus_start >= last_coords[1]: break
                    if int(fields[2]) <= last_coords[1]:
                        has_candidate = True
                        break

                # Cache SA alignments even if this alignment cannot support a locus on its own.
                has_sa = raw_read.has_tag('SA')
                sa_alignments, called_loci = self.supp_reads.get(raw_read.query_name, (None, None))
                if has_sa:
                    if sa_alignments is None:
                        sa_alignments, called_loci = [], []
                        self.supp_reads[raw_read.query_name] = (sa_alignments, called_loci)
                    sa_alignments.append(SupplementaryAlignment.from_read(raw_read, raw_cigar, raw_read))
                    called_loci.append([])
                if not has_candidate: # no candidate loci for this read, skip to next read
                    continue

                read = ExtendedRead.from_read(raw_read)
                alignment_changed = False

                # --- assign loci to read ---
                softclip_loci  = {'keys': [], 'loci': [], 'coords': [], 'flags': []}
                skipped_softclip_loci  = []
                supplementary_attempts = set()
                for row in locus_rows:
                    fields      = row.split('\t')
                    locus_start = int(fields[1])
                    locus_end   = int(fields[2])
                    locus_len   = locus_end - locus_start
                    motif       = fields[3] if len(fields) > 3 else None
                    locus_name  = fields[5] if len(fields) > 5 else None

                    read.loci.append((locus_start, locus_end))

                    # region boundary checks
                    if locus_start < first_coords[0]:
                        continue
                    if locus_start >= last_coords[1]:
                        continue    # outside this chunk: not genotyped here, but kept in read.loci

                    if not (first_coords[0] <= locus_start and locus_end <= last_coords[1]):
                        continue

                    locus_key = f'{chrom}:{locus_start}-{locus_end}-{motif}'
                    if self.locus_read_counts is not None:
                        counts = self.locus_read_counts[locus_key]
                        if raw_read.reference_start < locus_end and raw_read.reference_end > locus_start:
                            counts['overlap'] += 1
                    
                    # check if the locus is outside the read's reference boundaries check if it's in the softclipped region
                    softclip_result = None
                    if softclip_mode and locus_start - self.args.flank < read.ref_start and \
                        (start_softclip < DROP_DISTANCE and end_softclip < DROP_DISTANCE):
                        if sa_alignments is not None:
                            for sa_read in sa_alignments[:-1]:
                                # Checking if any of the upstream supplementary alignments cover the locus with flanks
                                if sa_read.reference_start <= locus_start - self.args.flank and locus_end + self.args.flank <= read.ref_end:
                                    if self.logger is not None: supplementary_attempts.add(locus_key)
                                    # this processes the upstream supplementary alignment and stretches the read
                                    sa_update = process_upstreamsa(self, self.ref, read, sa_read, locus_start - self.args.flank, locus_end + self.args.flank)
                                    if read.cigartuples[0][0] == 4 and softclip_mode:
                                        start_softclip = read.cigartuples[0][1]
                                    if read.cigartuples[-1][0] == 4 and softclip_mode:
                                        end_softclip = read.cigartuples[-1][1]
                                    if sa_update:
                                        alignment_changed = True
                                        del_softclip_idx = set()
                                        for idx in range(len(softclip_loci['keys'])):
                                            upstream   = softclip_loci['coords'][idx]['upstream']
                                            downstream = softclip_loci['coords'][idx]['downstream']
                                            if upstream is not None:
                                                if upstream[2] > start_softclip or upstream[3] > start_softclip:
                                                    del_softclip_idx.add(idx)
                                                if upstream[2] < end_softclip or upstream[3] < end_softclip:
                                                    del_softclip_idx.add(idx)
                                            if downstream is not None:
                                                if downstream[2] > start_softclip or downstream[3] > start_softclip:
                                                    del_softclip_idx.add(idx)
                                                if downstream[2] < end_softclip or downstream[3] < end_softclip:
                                                    del_softclip_idx.add(idx)
                                        softclip_loci['keys']   = [key for   idx, key   in enumerate(softclip_loci['keys'])   if idx not in del_softclip_idx]
                                        softclip_loci['loci']   = [locus for idx, locus in enumerate(softclip_loci['loci'])   if idx not in del_softclip_idx]
                                        softclip_loci['coords'] = [coord for idx, coord in enumerate(softclip_loci['coords']) if idx not in del_softclip_idx]
                                        softclip_loci['flags']  = [flag for  idx, flag  in enumerate(softclip_loci['flags'])  if idx not in del_softclip_idx]

                    needs_softclip = softclip_mode and (
                        locus_start - self.args.flank < read.ref_start or locus_end + self.args.flank > read.ref_end
                    )
                    if needs_softclip and start_softclip < DROP_DISTANCE and end_softclip < DROP_DISTANCE:
                        if self.locus_read_counts is not None:
                            counts['clip_checks'] += 1
                        softclip_result = check_flank(self, read, locus_start, locus_end, start_softclip, end_softclip)
                        # result structure {'upstream':   (ref_flank_start, ref_flank_end, query_flank_start, query_flank_end),
                        #                   'downstream': (ref_flank_start, ref_flank_end, query_flank_start, query_flank_end)}
                        if softclip_result is not None:
                            flank_order = check_flank_order(softclip_result)
                            if flank_order:
                                softclip_loci['keys'].append(f'{chrom}:{locus_start}-{locus_end}')
                                softclip_loci['loci'].append((chrom, locus_start, locus_end))
                                softclip_loci['coords'].append(softclip_result)
                                softclip_loci['flags'].append(None)
                            else:
                                softclip_loci['keys'].append(f'{chrom}:{locus_start}-{locus_end}')
                                softclip_loci['loci'].append((chrom, locus_start, locus_end))
                                softclip_loci['coords'].append(softclip_result)
                                softclip_loci['flags'].append('FLANK_ORDER_INVALID')
                    elif needs_softclip and not oversized_clip and self.logger is not None:
                        skipped_softclip_loci.append(locus_key)

                    left_flank  = min(self.args.flank, clamp_zero(locus_start - read.ref_start))
                    right_flank = min(self.args.flank, clamp_zero(read.ref_end  - locus_end))

                    read.left_flanks.append(left_flank)
                    read.right_flanks.append(right_flank)
                    read.loci_coords.append((locus_start - left_flank, locus_end + right_flank))

                    read.loci_keys.append(locus_key)
                    read.loci_data[locus_key] = ReadLocusInfo(halen=0, alen=0, rlen=locus_len, seq=[])
                    if locus_key not in self.cooper_loci_info:
                        self.cooper_loci_info[locus_key] = LocusInfo(chrom=chrom, start=locus_start, end=locus_end,
                                                                     motif=motif, name=locus_name)


                if skipped_softclip_loci:
                    # if the locus potentially falls in softclip but it wasn't rescued
                    self.logger.skip_softclip(read.query_name, start_softclip, end_softclip,
                                              DROP_DISTANCE, skipped_softclip_loci)

                for locus_key in supplementary_attempts:
                    self.locus_read_counts[locus_key]['sa_checks'] += 1
                before_softclip_start, before_softclip_end = read.ref_start, read.ref_end
                if softclip_mode and softclip_loci['coords']:
                    merged_coords = []
                    if sum([flag is None for flag in softclip_loci['flags']]) >= 1:
                        merged_coords = process_flanks(softclip_loci, read.ref_start, read.ref_end)
                    if len(merged_coords) > 0:
                        process_flank_stretches(self, read, merged_coords)
                        alignment_changed = True

                    for idx, locus_key in enumerate(read.loci_keys):
                        locus_start = self.cooper_loci_info[locus_key].start
                        locus_end   = self.cooper_loci_info[locus_key].end
                        left_flank  = min(self.args.flank, clamp_zero(locus_start - read.ref_start))
                        right_flank = min(self.args.flank, clamp_zero(read.ref_end  - locus_end))
                        read.left_flanks[idx]  = left_flank
                        read.right_flanks[idx] = right_flank
                        read.loci_coords[idx]  = (locus_start - left_flank, locus_end + right_flank)

                if has_sa and alignment_changed:
                    sa_alignments[-1] = SupplementaryAlignment.from_read(read, read.cigartuples, read.query_source)

                # locations which were considered for softclip processing but failed the flank order check are removed from the read's loci list
                del_locikeys = []
                for idx, locus_key in enumerate(read.loci_keys):
                    locus_start = self.cooper_loci_info[locus_key].start
                    locus_end   = self.cooper_loci_info[locus_key].end
                    left_flank  = min(self.args.flank, clamp_zero(locus_start - read.ref_start))
                    right_flank = min(self.args.flank, clamp_zero(read.ref_end  - locus_end))
                    if locus_start < read.ref_start or locus_end > read.ref_end:
                        del_locikeys.append(locus_key)
                    elif (left_flank >= 5 and right_flank >= 5 and read.ref_start <= locus_start - left_flank and locus_end + right_flank <= read.ref_end) \
                        or (left_flank  < 5 and softclip_result is None) \
                        or (right_flank < 5 and softclip_result is None):
                        read.left_flanks[idx]  = left_flank
                        read.right_flanks[idx] = right_flank
                        read.loci_coords[idx]  = (locus_start - left_flank, locus_end + right_flank)
                    else: del_locikeys.append(locus_key)

                read.loci_coords  = [coord for coord, key in zip(read.loci_coords, read.loci_keys) if key not in del_locikeys]
                read.left_flanks  = [flank for flank, key in zip(read.left_flanks, read.loci_keys) if key not in del_locikeys]
                read.right_flanks = [flank for flank, key in zip(read.right_flanks, read.loci_keys) if key not in del_locikeys]
                for del_key in del_locikeys:
                    # important to delete the key later
                    read.loci_keys.remove(del_key)
                    del read.loci_data[del_key]
                # Done filtering loci that failed the flank order check and updating the read's loci information accordingly
                if not read.loci_coords: continue

                read_required = True
                for key in read.loci_keys:
                    if key not in self.cooper_loci_data: continue
                    if self.cooper_loci_data[key].depth < self.args.max_reads or \
                        (self.cooper_loci_data[key].min_read_qual < 20 and  read.mean_qual >= 20) or \
                        (read.mean_qual > 20 and (10**(read.mean_qual/10) - 10**(self.cooper_loci_data[key].min_read_qual/10))) >= 500:
                        read_required = True
                        break
                    else:
                        read_required = False
                # if all loci have enough supporting reads with highest quality; this read is not processed
                if not read_required:
                    if self.locus_read_counts is not None:
                        for locus_key in read.loci_keys:
                            self.locus_read_counts[locus_key]['depth_cap'] += 1
                    continue

                for locus_key in read.loci_keys:
                    if locus_key not in self.cooper_loci_data:
                        locus = self.cooper_loci_info.get(locus_key)
                        self.cooper_loci_info[locus_key] = LocusInfo(chrom=self.chrom, start=locus.start, end=locus.end,
                                                                     motif=locus.motif, name=locus.name)
                        self.cooper_loci_data[locus_key] = LocusVariation()
                        self.cooper_loci_keys.append(locus_key)
                        self.cooper_loci_ends.append(locus.end)

                if '=' in read.sequence:
                    read.sequence = clean_eqsign_readseq(read.chrom, read.ref_start, read.cigartuples,
                                                         read.sequence, self.ref)

                # --- register read ---
                read_index   += 1
                read.index    = read_index

                self.cooper_read_ends.append(read.ref_end)
                self.cooper_read_indices.append(read.index)
                self.cooper_read_data[read.index] = ReadInfo(
                    start       = read.ref_start,
                    end         = read.ref_end,
                    name        = read.query_name,
                    snps        = set(),
                    dels        = [],
                    methylation = [],
                    mean_qual   = read.mean_qual,
                    left_flank  = read.left_flanks,
                    right_flank = read.right_flanks
                )

                # --- haplotag extraction ---
                read.haplotag = [False, None]
                if self.args.haplotag and read.has_tag(self.args.haplotag):
                    read.haplotag = [True, read.get_tag(self.args.haplotag), read.get_tag('PS') if read.has_tag('PS') else None]

                if read.has_tag('cs'):
                    parse_cstag(self, read)
                else:
                    parse_cigar(self, read)

                # Parse modified bases from the original record that supplied the query.
                source = read.query_source
                if source.has_tag('MM') or source.has_tag('Mm'):
                    for (base, _, modification), calls in (source.modified_bases or {}).items():
                        if base == 'C' and modification == 'm':
                            mm_tag_extract(read, calls)
                            self.cooper_read_data[read_index].methylation = read.methylation_calls
                            break

                # --- populate loci data ---
                for locus_key, locus_read_info in read.loci_data.items():
                    if not locus_read_info.seq: continue

                    # Making sure the locus is not already genotyped for this read (in case of supplementary alignments)
                    checked_insupp = False
                    if has_sa:
                        # not checked before
                        for supp_lkeys in called_loci[:-1]:
                            if locus_key in supp_lkeys:
                                checked_insupp = True
                                break
                        if not checked_insupp:
                            called_loci[-1].append(locus_key)
                    if checked_insupp: continue

                    if self.locus_read_counts is not None:
                        counts = self.locus_read_counts[locus_key]
                        counts['spanning'] += 1
                        locus = self.cooper_loci_info[locus_key]
                        if locus.start < before_softclip_start or locus.end > before_softclip_end:
                            counts['clip_rescue'] += 1
                        elif locus.start < raw_read.reference_start or locus.end > raw_read.reference_end:
                            counts['sa_rescue'] += 1

                    ldata = self.cooper_loci_data[locus_key]
                    if ldata.depth >= self.args.max_reads:
                        if read.mean_qual > ldata.min_read_qual:
                            ldata.reads.append(read.index)
                            ldata.depth += 1
                            ldata.read_alens[read.index]     = [locus_read_info.halen, locus_read_info.alen]
                            ldata.read_aseqs[read.index]     = locus_read_info.seq
                            ldata.read_haplotags[read.index] = read.haplotag[1]
                            ldata.read_names[read.index]     = read.query_name
                            ldata.read_strands[read.index]   = read.is_forward
                            if self.args.haplotag and read.has_tag(self.args.haplotag):
                                if read.haplotag[2] is not None: ldata.read_haplotag_ps[read.index] = read.haplotag[2]
                            # remove lowest quality read
                            if ldata.min_qual_read in ldata.reads:
                                ldata.reads.remove(ldata.min_qual_read)
                                del ldata.read_alens[ldata.min_qual_read]
                                del ldata.read_aseqs[ldata.min_qual_read]
                                del ldata.read_haplotags[ldata.min_qual_read]
                                ldata.read_haplotag_ps.pop(ldata.min_qual_read, None)
                                ldata.depth -= 1
                            # update minimum quality read
                            ldata.min_read_qual = float('inf')
                            for r in ldata.reads:
                                if ldata.min_read_qual > self.cooper_read_data[r].mean_qual:
                                    ldata.min_read_qual = self.cooper_read_data[r].mean_qual
                                    ldata.min_qual_read = r

                    else:
                        ldata.reads.append(read.index)
                        ldata.depth += 1
                        ldata.read_alens[read.index]     = [locus_read_info.halen, locus_read_info.alen]
                        ldata.read_aseqs[read.index]     = locus_read_info.seq
                        ldata.read_haplotags[read.index] = read.haplotag[1]
                        ldata.read_names[read.index]     = read.query_name
                        ldata.read_strands[read.index]   = read.is_forward
                        if self.args.haplotag and read.has_tag(self.args.haplotag):
                            if read.haplotag[2] is not None: ldata.read_haplotag_ps[read.index] = read.haplotag[2]
                        if ldata.min_read_qual > read.mean_qual:
                            ldata.min_read_qual = read.mean_qual
                            ldata.min_qual_read = read.index

        # --- flush remaining loci ---
        while self.cooper_loci_ends:
            genotyped_count  += self.locus_processor()
            self.tick_progress()

        while self.next_locus_key is not None:
            if self.next_locus_key in self.genotyped_loci:
                print(*self.genotyped_loci[self.next_locus_key], file=self.outhandle, sep='\t')
                del self.genotyped_loci[self.next_locus_key]
            else:
                self.finish_unwritten_locus(self.next_locus_key)
            self.next_locus_key = next(self.region_itr, None)


    def finish_unwritten_locus(self, locus_key):
        if self.logger is not None:
            if locus_key in self.logged_skipped_loci:
                self.logged_skipped_loci.remove(locus_key)
            else:
                with self.logger.locus(locus_key):
                    self.log_skipped_locus('no_reads')
                    self.log_locus_read_counts(locus_key, 0)
        if self.args.gvcf:
            write_uncovered_call(self, *break_locuskey(locus_key))
        self.tick_progress()

    def log_skipped_locus(self, reason, locus_data=None):
        self.logger.counts['skip', reason] += 1
        details = ''
        if locus_data is not None:
            self.logger.counts['locus', 'no_call'] += 1
            details = f' (locus depth {locus_data.depth}, --min-reads {self.args.min_reads})'
        self.logger.debug('Skipped locus. %s%s.', SKIP_LABELS[reason], details, extra={'section': 'Outcome'})

    def log_locus_read_counts(self, locus_key, retained, *, called=False):
        counts = self.locus_read_counts.pop(locus_key, Counter())
        self.logger.debug(
            'Aligned overlaps after mapping and window filters %d | Usable spans before depth selection %d | '
            'Bypassed at depth cap %d | Retained for genotyping %d',
            counts['overlap'], counts['spanning'], counts['depth_cap'], retained,
            extra={'section': 'Read support'},
        )
        if self.args.use_softclip or self.args.amplicon:
            self.logger.debug(
                'Soft-clip checks %d, usable rescued spans %d | Supplementary checks %d, usable rescued spans %d',
                counts['clip_checks'], counts['clip_rescue'],
                counts['sa_checks'], counts['sa_rescue'],
                extra={'section': 'Flank rescue'},
            )
        if counts['clip_rescue']:
            self.logger.counts['rescue', 'clip'] += 1
            if called:
                self.logger.counts['rescue_called', 'clip'] += 1
        if counts['sa_rescue']:
            self.logger.counts['rescue', 'sa'] += 1
            if called:
                self.logger.counts['rescue_called', 'sa'] += 1

    def locus_processor(self):
        """
        Genotype the next queued locus using collected read data.

        :return: 1 if locus was successfully genotyped, 0 otherwise
        """
        self.cooper_loci_ends.pop(0)
        locus_key   = self.cooper_loci_keys.pop(0)
        if self.logger is None:
            return self.genotype_locus(locus_key)
        with self.logger.locus(locus_key):
            return self.genotype_locus(locus_key)

    def genotype_locus(self, locus_key):
        if locus_key not in self.cooper_loci_data:
            if self.logger is not None:
                self.log_skipped_locus('no_reads')
                self.log_locus_read_counts(locus_key, 0)
            write_fail_call(self, locus_key)
            return 0

        locus_data  = self.cooper_loci_data[locus_key]
        locus       = self.cooper_loci_info[locus_key]

        # --- fetch neighbouring loci ---
        locus_data.neighbors = [
            (int(r.split('\t')[1]), int(r.split('\t')[2]), r.split('\t')[3])
            for r in self.tbx.fetch(self.chrom, max(0, locus.start - self.args.flank), locus.end + self.args.flank)
        ]

        # --- ensure sorted SNPs are populated ---
        if not self.cooper_sorted_snps:
            for pos in self.cooper_snp_data:
                self.cooper_sorted_snps.add(pos)

        # --- process locus ---
        process_locus(self, locus_key)

        locus_data    = self.cooper_loci_data[locus_key]
        read_seqs     = locus_data.read_aseqs

        # --- category 1 — homozygous ---
        if locus_data.hap_category == 1:
            if self.logger is not None:
                self.logger.debug('Method homozygous call', extra={'section': 'Genotyping'})
            read_seqs = [read_seqs[rid][0] for rid in locus_data.reads]
            alen_list    = [len(s) for s in read_seqs]
            lower, upper = (round(x) for x in np.percentile(np.array(alen_list), [2.5, 97.5]))
            ucluster     = [str(a) for a in sorted([x for x in alen_list if x < lower or x > upper])]

            seq_counter = {}
            for seq in read_seqs:
                try: seq_counter[seq] += 1
                except KeyError: seq_counter[seq] = 1
            max_allele = max(seq_counter, key=seq_counter.get) if seq_counter else None

            if len(read_seqs) == 0 or max_allele == '':
                # homozygous deletion genotype
                ALT = '<DEL>'
                locus_data.gt_alens  = (0, 0)
                if ucluster: locus_data.gt_ucluster = ('-'.join(ucluster), '-'.join(ucluster), None)
                locus_data.gt_arange = (f'{lower}-{upper}', f'{lower}-{upper}')
                locus_data.gt_aseqs  = (ALT, ALT)

            elif max_allele == self.ref.fetch(locus.chrom, locus.start, locus.end):
                # homozygous reference genotype
                ALT = '.'
                ref_allele = self.ref.fetch(locus.chrom, locus.start, locus.end)
                meth_data  = calculate_methylation(self, locus_data.reads, locus_data.read_methylation, ref_allele)
                locus_data.gt_alens  = (locus.length, locus.length)
                if ucluster: locus_data.gt_ucluster = ('-'.join(ucluster), '-'.join(ucluster), None)
                locus_data.gt_arange = (f'{lower}-{upper}', f'{lower}-{upper}')
                locus_data.gt_aseqs  = (max_allele, max_allele)
                locus_data.hap_meth_data  = (meth_data, meth_data)
                if self.args.decompose:
                    decomp_seq, nonrep_fraction = motif_decomposition(max_allele, locus.motif_length)
                    lpm, lpcn  = longest_pure_repeat(decomp_seq, locus.motif)
                    locus_data.gt_decomp_seqs = (decomp_seq, decomp_seq)
                    locus_data.gt_lpm         = (lpm, lpm)
                    locus_data.gt_lpcn        = (lpcn, lpcn)

            else:
                ALT, allele_length = alt_sequence(
                    locus_data.read_aseqs, locus_data.reads, self.args.amplicon, self.poa_aligner,
                    locus_key=locus_key, logger=self.logger, read_names=locus_data.read_names,
                )
                meth_data = calculate_methylation(self, locus_data.reads, locus_data.read_methylation, ALT)
                locus_data.gt_alens       = (len(ALT), len(ALT))
                if ucluster: locus_data.gt_ucluster    = ('-'.join(ucluster), '-'.join(ucluster), None)
                locus_data.gt_arange      = (f'{lower}-{upper}', f'{lower}-{upper}')
                locus_data.gt_aseqs       = (ALT, ALT)
                locus_data.hap_meth_data  = (meth_data, meth_data)
                if self.args.decompose:
                    decomp_seq, nonrep_fraction = motif_decomposition(ALT, locus.motif_length)
                    lpm, lpcn  = longest_pure_repeat(decomp_seq, locus.motif)
                    locus_data.gt_decomp_seqs = (decomp_seq, decomp_seq)
                    locus_data.gt_lpm         = (lpm, lpm)
                    locus_data.gt_lpcn        = (lpcn, lpcn)

            if self.args.detailed:
                write_reads_report(self, locus_key, locus_data, locus_data.reads, 'H1') # hap_label is 'H1' for homozygous loci

            write_homozygous_call(self, locus_key)
            locus_data.is_genotyped = 1

        # --- category 2 — ambiguous ---
        elif locus_data.hap_category == 2:
            analyse_genotype(self, locus_key)

        # --- category 3 — phased / heterozygous ---
        elif locus_data.hap_category == 3:
            if self.logger is not None:
                self.logger.debug('Method read haplotags', extra={'section': 'Genotyping'})
            allele_count = {}
            phased_reads = set()
            alen_lists   = []

            for h, hap_reads in enumerate(locus_data.hap_read_sets):
                phased_reads |= set(hap_reads)
                seqs      = [read_seqs[rid][0] for rid in hap_reads if read_seqs[rid][0]]
                alen_list = [len(read_seqs[rid][0]) for rid in hap_reads]
                alen_lists.append(alen_list)
                lower, upper = (round(x) for x in np.percentile(np.array(alen_list), [2.5, 97.5]))
                # lengths of the repeat in reads that are unclustered (i.e., outside the 2.5th and 97.5th percentiles)
                ucluster     = [str(a) for a in sorted([x for x in alen_list if x < lower or x > upper])]

                if seqs:
                    ALT, allele_length = alt_sequence(
                        locus_data.read_aseqs, hap_reads, self.args.amplicon, self.poa_aligner,
                        locus_key=locus_key, logger=self.logger, read_names=locus_data.read_names, allele_group=f'H{h + 1}',
                    )
                    allele_length = len(ALT)
                else:
                    ALT           = '<DEL>'
                    allele_length = 0

                key = allele_length if allele_length not in allele_count \
                      else str(allele_length)
                allele_count[key] = len(hap_reads)

                meth_data = calculate_methylation(self, hap_reads, locus_data.read_methylation, ALT)
                if h == 0:
                    locus_data.gt_aseqs        = (ALT, locus_data.gt_aseqs[1])
                    locus_data.gt_alens        = (allele_length, locus_data.gt_alens[1])
                    locus_data.gt_arange       = (f'{lower}-{upper}', locus_data.gt_arange[1])
                    locus_data.gt_ucluster     = ('-'.join(ucluster), locus_data.gt_ucluster[1], None)
                    locus_data.hap_meth_data   = (meth_data, locus_data.hap_meth_data[1])
                    if self.args.decompose and ALT != '<DEL>':
                        decomp_seq, nonrep_fraction = motif_decomposition(ALT, locus.motif_length)
                        lpm, lpcn  = longest_pure_repeat(decomp_seq, locus.motif)
                        locus_data.gt_decomp_seqs  = (decomp_seq, locus_data.gt_decomp_seqs[1])
                        locus_data.gt_lpm          = (lpm, locus_data.gt_lpm[1])
                        locus_data.gt_lpcn         = (lpcn, locus_data.gt_lpcn[1])
                else:
                    locus_data.gt_aseqs        = (locus_data.gt_aseqs[0], ALT)
                    locus_data.gt_alens        = (locus_data.gt_alens[0], allele_length)
                    locus_data.gt_ucluster     = (locus_data.gt_ucluster[0], '-'.join(ucluster), None)
                    locus_data.gt_arange       = (locus_data.gt_arange[0], f'{lower}-{upper}')
                    locus_data.hap_meth_data   = (locus_data.hap_meth_data[0], meth_data)
                    if self.args.decompose and ALT != '<DEL>':
                        decomp_seq, nonrep_fraction = motif_decomposition(ALT, locus.motif_length)
                        lpm, lpcn  = longest_pure_repeat(decomp_seq, locus.motif)
                        locus_data.gt_decomp_seqs  = (locus_data.gt_decomp_seqs[0], decomp_seq)
                        locus_data.gt_lpm          = (locus_data.gt_lpm[0], lpm)
                        locus_data.gt_lpcn         = (locus_data.gt_lpcn[0], lpcn)

                if self.args.detailed:
                    write_reads_report(self, locus_key, locus_data, hap_reads, f'H{h+1}') # hap_label is 'H1' or 'H2' for heterozygous loci

            (l1, u1) = np.percentile(alen_lists[0], [2.5, 97.5])
            (l2, u2) = np.percentile(alen_lists[1], [2.5, 97.5])
            allele_range = f'{l1}-{u1},{l2}-{u2}'
            # lengths of the repeat in reads that are unclustered (i.e., outside the 2.5th and 97.5th percentiles)
            ucluster = [str(len(read_seqs[rid][0])) for rid in locus_data.reads if rid not in phased_reads]
            if ucluster:
                locus_data.gt_ucluster = (locus_data.gt_ucluster[0], locus_data.gt_ucluster[1], '-'.join([str(x) for x in sorted(ucluster)]))
            if self.args.detailed:
                ucluster_reads = [rid for rid in locus_data.reads if rid not in phased_reads]
                write_reads_report(self, locus_key, locus_data, ucluster_reads, 'OL') # hap_label is 'OL' for outlier alleles

            write_heterozygous_call(self, locus_key)
            locus_data.is_genotyped = 1

        if not locus_data.is_genotyped:
            if self.logger is not None:
                reason = SKIP_REASONS.get(locus_data.skip_code, 'unresolved')
                self.log_skipped_locus(reason, locus_data)
            if locus_data.hap_category not in (1, 2, 3) and locus_data.skip_code == 0:
                write_fail_call(self, locus_key)
            elif self.logger is not None:
                self.logged_skipped_loci.add(locus_key)
        elif self.logger is not None:
            self.logger.counts['locus', 'called'] += 1
            support = [len(reads) for reads in locus_data.hap_read_sets]
            if locus_data.hap_category == 1:
                support = [len(locus_data.reads)]
            elif self.haploid or (support[1] == 0 or locus_data.hap_read_sets[0] == locus_data.hap_read_sets[1]):
                support = support[:1]
            self.logger.debug(
                'Called. Supporting reads by allele group %s', ', '.join(map(str, support)),
                extra={'section': 'Outcome'},
            )

        if self.logger is not None:
            self.log_locus_read_counts(locus_key, len(locus_data.reads), called=locus_data.is_genotyped)

        # --- cleanup ---
        del self.cooper_loci_data[locus_key]
        del self.cooper_loci_info[locus_key]

        return locus_data.is_genotyped
