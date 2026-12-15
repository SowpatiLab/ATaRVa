from collections import Counter
from itertools   import chain
from hdbscan     import HDBSCAN

import random
import warnings
import pyabpoa    as pa
import statistics as stats
import numpy      as np

from ATARVA.alignment_memory import large_alignment

MAX_POA_LEN   = 7000    # POA memory grows ~quadratically with length; tune on your data
# Upper bound on sequence-by-graph cells for aligners kept in the worker cache.
MAX_CACHED_POA_CELLS = 8_000_000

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


def filter_length_outliers(seqs, seq_lens, min_reads=2, min_cluster_frac=0.7):
    """
    Drops reads whose length is an outlier (HDBSCAN GLOSH score > 0.9) before consensus.

    Shortcuts give the same result as the HDBSCAN fit without running it:
    - all lengths equal: every outlier score is 0, nothing is dropped.
    - one length occurs >= min_cluster_size + 1 times: those reads have core distance 0
      (infinite lambda), so lambda_max is infinite and every read of another length scores
      inf/inf = NaN, which fails `<= 0.9`; only the dominant length is kept.

    param seqs: list of sequences
    param seq_lens: their lengths
    return: the kept sequences (all of them if fewer than min_reads would remain)
    """

    min_cluster = max(min_reads, int(min_cluster_frac * len(seq_lens)))
    top_len, top_n = Counter(seq_lens).most_common(1)[0]

    if top_n == len(seq_lens):
        return seqs
    if top_n >= min_cluster + 1:
        return [seq for seq, slen in zip(seqs, seq_lens) if slen == top_len]

    clusterer = HDBSCAN(min_cluster_size = min_cluster, allow_single_cluster = True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning, module="hdbscan")
        outlier_scores = clusterer.fit(np.array(seq_lens).reshape(-1, 1)).outlier_scores_
    filtered_seqs = [seq for seq, score in zip(seqs, outlier_scores) if score <= 0.9]
    return filtered_seqs if len(filtered_seqs) >= min_reads else seqs


def consensus_seq_poa(seqs, amplicon, poa_aligner):
    """
    Builds a consensus sequence from a list of sequences using Partial Order Alignment (POA) algorithm.

    param seqs: list of sequences to build consensus from
    param amplicon: boolean indicating if the sequences are from an amplicon
    param poa_aligner: worker cache of aligners keyed by consensus algorithm
    return: consensus sequence
    """

    seq_lens   = [len(s) for s in seqs]
    MIN_READS  = 2
    MIN_CLUSTER_FRAC = 0.7

    if len(seqs) == 1:
        return seqs[0]

    if min(seq_lens) == 0:
        print(f"Warning: Found {seq_lens.count(0)} empty sequences in the input. Ignoring them for consensus generation.")

    seqs = filter_length_outliers(seqs, seq_lens, MIN_READS, MIN_CLUSTER_FRAC)

    cons_algrm = 'MF' if len(seqs) < 7 else 'HB'
    seq_lens = [len(s) for s in seqs]
    median_len = stats.median_high(seq_lens)
    max_len    = max(seq_lens)

    if max_len > MAX_POA_LEN:                          # cap length
        # cheap path: column-wise majority over reads of the median length
        fseqs = [s for s, l in zip(seqs, seq_lens) if l == median_len]
        return ''.join(Counter(bases).most_common(1)[0][0] for bases in zip(*fseqs))

    sorted_seqs = seq_organiser(seqs) if not amplicon else seq_alter_median(seqs)
    # Graph nodes are bounded by the total length of the input sequences.
    # abPOA retains its largest alignment buffer for the life of the aligner.
    if max_len * sum(seq_lens) >= MAX_CACHED_POA_CELLS:
        with large_alignment():
            return pa.msa_aligner(cons_algrm=cons_algrm).msa(
                sorted_seqs, out_cons=True, out_msa=False
            ).cons_seq[0]

    aligner = poa_aligner.get(cons_algrm)
    if aligner is None:
        aligner = poa_aligner[cons_algrm] = pa.msa_aligner(cons_algrm=cons_algrm)
    return aligner.msa(sorted_seqs, out_cons=True, out_msa=False).cons_seq[0]
