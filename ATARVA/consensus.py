from collections import Counter
from itertools   import chain
from hdbscan     import HDBSCAN
from contextlib  import nullcontext

import random
import warnings
import pyabpoa    as pa
import statistics as stats
import numpy      as np

from ATARVA.alignment_memory import large_alignment

# Upper bound on sequence-by-graph cells for aligners kept in the worker cache.
MAX_CACHED_POA_CELLS  = 8_000_000
POA_LOCK_BYTES        = 1024**3     # 1 GiB threshold for using a lock to prevent multiple workers from running large POAs simultaneously
POA_SKIP_BYTES        = 8*1024**3   # 8 GiB threshold for skipping POA and using a median-length consensus instead
POA_DP_BYTES_PER_CELL = 20          # estimaetd bytes per cell for the dynamic programming matrix in abPOA; includes traceback and other overhead
BYTES_PER_GB          = 10**9

def seq_organiser(seqs):
    """
    organises the sequences in descending order of their lengths and returns a flat list of sequences.

    param seqs: list of sequences to be organised
    return: flat list of sequences organised in descending order of their lengths
    """

    seq_lens = {}
    for seq in seqs:
        slen = len(seq)
        if slen in seq_lens:
            seq_lens[slen].append(seq)
        else:
            seq_lens[slen] = [seq]
    sorted_seqs = sorted(seq_lens.values(), key=lambda x : len(x), reverse=True)
    flat_list   = list(chain.from_iterable(sorted_seqs))
    del seq_lens, sorted_seqs
    return flat_list


def seq_alter_median(seqs):
    """
    Organises the sequences in descending order of their lengths and returns a flat list of sequences with
    the median length sequence in the middle and the rest of the sequences alternatively arranged on either side.
    
    param seqs: list of sequences to be organised
    return: flat list of sequences with median length sequence in the middle and the rest of the sequences alternatively arranged on either side
    """
    
    odd         = len(seqs) %2 == 1
    sorted_seqs = sorted(seqs)
    median_idx  = len(sorted_seqs)//2
    upper_batch = sorted_seqs[median_idx:] # 1st half
    lower_batch = sorted_seqs[:median_idx][::-1] # reversed 2nd half
    insert_idx  = []
    increment   = 1
    for x in list(range(len(upper_batch))): # adjusted indices to insert the lower batch seqs alternatively
        insert_idx.append(x + increment)
        increment += 1
    low_idx   = 0
    break_idx = insert_idx[-1] # Have to break the follwoing loop for even numbers of the total reads, because the lower batch will have one seq lesser than upper batch
    for idx in insert_idx:
        if odd and (break_idx == idx): break
        upper_batch.insert(idx, lower_batch[low_idx]) # Direct alternative insertion of lower batch seqs into upper batch
        low_idx += 1
    del sorted_seqs, lower_batch
    return upper_batch


def filter_length_outliers(seqs, seq_lens, min_reads=2, min_cluster_frac=0.7, *, removed_indices=None):
    """
    Drops reads whose length is an outlier (HDBSCAN GLOSH score > 0.9) before consensus.

    Shortcuts give the same result as the HDBSCAN fit without running it:
    - all lengths equal: every outlier score is 0, nothing is dropped.
    - one length occurs >= min_cluster_size + 1 times: those reads have core distance 0
      (infinite lambda), so lambda_max is infinite and every read of another length scores
      inf/inf = NaN, which fails `<= 0.9`; only the dominant length is kept.

    param seqs: list of sequences
    param seq_lens: their lengths
    param removed_indices: optional list to receive the indices actually removed
    return: the kept sequences (all of them if fewer than min_reads would remain)
    """

    min_cluster = max(min_reads, int(min_cluster_frac * len(seq_lens)))
    top_len, top_n = Counter(seq_lens).most_common(1)[0]

    if top_n == len(seq_lens):
        return seqs
    if top_n >= min_cluster + 1:
        keep = [length == top_len for length in seq_lens]
    else:
        clusterer = HDBSCAN(min_cluster_size = min_cluster, allow_single_cluster = True)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=RuntimeWarning, module="hdbscan")
            outlier_scores = clusterer.fit(np.array(seq_lens).reshape(-1, 1)).outlier_scores_
        keep = outlier_scores <= 0.9
    filtered_seqs = [seq for seq, retained in zip(seqs, keep) if retained]
    if len(filtered_seqs) < min_reads:
        return seqs
    if removed_indices is not None:
        removed_indices.extend(i for i, retained in enumerate(keep) if not retained)
    return filtered_seqs


def consensus_seq_poa(seqs, amplicon, poa_aligner, *, locus_key=None, logger=None, read_names=None, allele_group='H1'):
    """
    Builds a consensus sequence from a list of sequences using Partial Order Alignment (POA) algorithm.

    param seqs: list of sequences to build consensus from
    param amplicon: boolean indicating if the sequences are from an amplicon
    param poa_aligner: worker cache of aligners keyed by consensus algorithm
    param locus_key: locus identifier for the debug log
    param logger: worker debug logger, if enabled
    param read_names: read names in the same order as seqs, if available
    return: consensus sequence
    """

    seq_lens   = [len(s) for s in seqs]
    MIN_READS  = 2
    MIN_CLUSTER_FRAC = 0.7

    if len(seqs) == 1:
        return seqs[0]

    if min(seq_lens) == 0:
        print(f"Warning: Found {seq_lens.count(0)} empty sequences in the input. Ignoring them for consensus generation.")

    removed_indices = [] if logger is not None else None    # filtered out sequences will be logged in debug mode
    seqs = filter_length_outliers(seqs, seq_lens, MIN_READS, MIN_CLUSTER_FRAC, removed_indices=removed_indices)
    if removed_indices:
        removed = [
            f"{read_names[i]} ({seq_lens[i]} bp)" if read_names is not None else f"{seq_lens[i]} bp"
            for i in removed_indices
        ]
        logger.debug(
            "%s;%s removed %d of %d reads as consensus length outliers. Removed reads %s",
            locus_key, allele_group, len(removed), len(seq_lens), ', '.join(removed), extra={'section': 'Consensus'},
        )

    cons_algrm = 'MF' if len(seqs) < 7 else 'HB'
    seq_lens = [len(s) for s in seqs]
    median_len = stats.median_high(seq_lens)
    max_len    = max(seq_lens)

    sorted_seqs        = seq_organiser(seqs) if not amplicon else seq_alter_median(seqs)
    estimated_cells    = max_len * sum(seq_lens)
    estimated_dp_bytes = estimated_cells * POA_DP_BYTES_PER_CELL

    if estimated_dp_bytes > POA_SKIP_BYTES:                          # cap length
        fseqs = [s for s, l in zip(seqs, seq_lens) if l == median_len]
        if logger is not None:
            logger.debug(
                "%s;%s skipped POA because estimated DP memory (%.3g GB) exceeds the limit (%.3g GB). "
                "Median-length consensus used %d of %d reads remaining after outlier filtering (median %d bp).",
                locus_key, allele_group, estimated_dp_bytes / BYTES_PER_GB, POA_SKIP_BYTES / BYTES_PER_GB,
                len(fseqs), len(seqs), median_len, extra={'section': 'Consensus'},
            )
        # cheap path: column-wise majority over reads of the median length
        return ''.join(Counter(bases).most_common(1)[0][0] for bases in zip(*fseqs))

    # Graph nodes are bounded by the total length of the input sequences.
    # abPOA retains its largest alignment buffer for the life of the aligner.
    if estimated_cells >= MAX_CACHED_POA_CELLS:
        # acquires a lock to prevent multiple workers from running large alignments simultaneously, which could exceed memory limits.
        lock = large_alignment() if estimated_dp_bytes >= POA_LOCK_BYTES else nullcontext()
        # this creates a new aligner for this consensus generation
        # and destroys it after use so it doesn't occupy memory in the worker cache
        with lock:
            return pa.msa_aligner(cons_algrm=cons_algrm).msa(
                sorted_seqs, out_cons=True, out_msa=False
            ).cons_seq[0]

    aligner = poa_aligner.get(cons_algrm)
    if aligner is None:
        aligner = poa_aligner[cons_algrm] = pa.msa_aligner(cons_algrm=cons_algrm)
    return aligner.msa(sorted_seqs, out_cons=True, out_msa=False).cons_seq[0]
