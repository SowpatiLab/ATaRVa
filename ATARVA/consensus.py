from collections import Counter
from itertools   import chain
from hdbscan     import HDBSCAN
from contextlib  import nullcontext

import random
import warnings
import pyabpoa    as pa
import statistics as stats
import numpy      as np

from ATARVA.alignment_memory import BYTES_PER_GB, large_alignment, worker_poa_budget

# Upper bound on sequence-by-graph cells for aligners kept in the worker cache.
MAX_CACHED_POA_CELLS  = 8_000_000
POA_LOCK_BYTES        = 1024**3     # 1 GiB threshold for using a lock to prevent multiple workers from running large POAs simultaneously
POA_SKIP_BYTES        = 8*1024**3   # Default POA memory limit when --mem is omitted.
POA_DP_BYTES_PER_CELL = 20          # Estimated bytes per DP cell, including traceback and other overhead.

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


def select_poa_subset(seqs, lengths, median_len, limit_bytes):
    """Seed with a median-length read and add every candidate that fits the budget."""
    if POA_DP_BYTES_PER_CELL * median_len ** 2 > limit_bytes:
        return [], 0

    # Break equal-distance ties by sequence so debug mode and read order cannot change the subset.
    candidates = sorted(zip(lengths, seqs), key=lambda read: (abs(read[0] - median_len), read[1]))
    _, seed    = candidates[0]
    selected   = [seed]
    longest    = total_length = median_len
    estimated  = POA_DP_BYTES_PER_CELL * longest * total_length

    for length, seq in candidates[1:]:
        candidate_max = max(longest, length)
        candidate_bytes = POA_DP_BYTES_PER_CELL * candidate_max * (total_length + length)
        if candidate_bytes <= limit_bytes:
            selected.append(seq)
            longest = candidate_max
            total_length += length
            estimated = candidate_bytes
    return selected, estimated


def _try_poa(seqs, amplicon, poa_aligner, estimated_bytes, budget):
    """Return a consensus, or the updated headroom if the reservation was denied."""
    lock = large_alignment() if estimated_bytes >= POA_LOCK_BYTES else nullcontext()
    reservation = budget.reserve(estimated_bytes) if budget is not None else nullcontext()
    with lock, reservation as available:
        if available is not None:
            return None, available

        sorted_seqs = seq_alter_median(seqs) if amplicon else seq_organiser(seqs)
        cons_algrm = 'MF' if len(seqs) < 7 else 'HB'
        # abPOA keeps its largest buffer. Release temporary aligners before the reservation ends.
        if budget is not None or estimated_bytes >= MAX_CACHED_POA_CELLS * POA_DP_BYTES_PER_CELL:
            return pa.msa_aligner(cons_algrm=cons_algrm).msa(sorted_seqs, out_cons=True, out_msa=False).cons_seq[0], None
        aligner = poa_aligner.get(cons_algrm)
        if aligner is None:
            aligner = poa_aligner[cons_algrm] = pa.msa_aligner(cons_algrm=cons_algrm)
        return aligner.msa(sorted_seqs, out_cons=True, out_msa=False).cons_seq[0], None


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

    seq_lens   = [len(s) for s in seqs]
    median_len = stats.median_high(seq_lens)

    estimated_dp_bytes = max(seq_lens) * sum(seq_lens) * POA_DP_BYTES_PER_CELL
    budget = worker_poa_budget()
    skip_bytes = budget.limit_bytes if budget is not None else POA_SKIP_BYTES

    if estimated_dp_bytes <= skip_bytes:
        result, available = _try_poa(seqs, amplicon, poa_aligner, estimated_dp_bytes, budget)
        if available is None:
            if logger is not None:
                logger.debug(
                    '%s;%s used full POA with %d reads remaining after outlier filtering '
                    '(lengths %d-%d bp, estimated DP memory %.3g GB).',
                    locus_key, allele_group, len(seqs), min(seq_lens), max(seq_lens), estimated_dp_bytes / BYTES_PER_GB,
                    extra={'section': 'Consensus'},
                )
            return result
        skip_bytes = available
    elif budget is not None:
        skip_bytes = budget.headroom()

    # Retry once with a smaller subset if worker RSS grows before the reservation.
    for _ in range(2):
        selected, subset_bytes = select_poa_subset(seqs, seq_lens, median_len, skip_bytes)
        if len(selected) < 2:
            break
        result, available = _try_poa(selected, amplicon, poa_aligner, subset_bytes, budget)
        if available is None:
            if logger is not None:
                selected_lengths = [len(seq) for seq in selected]
                logger.debug(
                    '%s;%s used subset POA with %d of %d reads remaining after outlier filtering '
                    '(lengths %d-%d bp, estimated DP memory %.3g GB, full POA estimate %.3g GB).',
                    locus_key, allele_group, len(selected), len(seqs), min(selected_lengths), max(selected_lengths),
                    subset_bytes / BYTES_PER_GB, estimated_dp_bytes / BYTES_PER_GB, extra={'section': 'Consensus'},
                )
            return result
        skip_bytes = available

    fseqs = [seq for seq, length in zip(seqs, seq_lens) if length == median_len]
    if logger is not None:
        logger.debug(
            "%s;%s skipped POA because estimated DP memory (%.3g GB) exceeds the limit (%.3g GB). "
            "Median-length consensus used %d of %d reads remaining after outlier filtering (median %d bp).",
            locus_key, allele_group, estimated_dp_bytes / BYTES_PER_GB, skip_bytes / BYTES_PER_GB,
            len(fseqs), len(seqs), median_len, extra={'section': 'Consensus'},
        )
    return ''.join(Counter(bases).most_common(1)[0][0] for bases in zip(*fseqs))
