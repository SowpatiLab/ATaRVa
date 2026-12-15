from contextlib import nullcontext


_worker_lock = None


def set_worker_alignment_lock(lock):
    """Install the lock shared by the genotyping workers in this run."""
    global _worker_lock
    _worker_lock = lock


def large_alignment():
    """Serialize large native alignments across workers."""
    return _worker_lock if _worker_lock is not None else nullcontext()
