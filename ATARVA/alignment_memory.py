from contextlib import ExitStack, contextmanager, nullcontext
from multiprocessing import BoundedSemaphore


BYTES_PER_GB = 10**9
ASSUMED_WORKER_BYTES = 480_000_000 # assumes max memory usage of 480 MB per single worker thread
_worker_lock = None
_worker_poa_budget = None


def set_worker_alignment_lock(lock):
    """Install the lock shared by the genotyping workers in this run."""
    global _worker_lock
    _worker_lock = lock


def large_alignment():
    """Serialize large native alignments across workers."""
    return _worker_lock if _worker_lock is not None else nullcontext()


class PoaMemoryBudget:
    """Set fixed POA limits from the sample budget and worker count."""

    def __init__(self, limit_bytes, *, workers):
        self.limit_bytes = max(0, limit_bytes - ASSUMED_WORKER_BYTES * workers)
        self.worker_limit_bytes = self.limit_bytes // workers
        self._workers = workers
        self._slots = BoundedSemaphore(workers) if workers > 1 else None

    @contextmanager
    def alignment(self, size):
        """Run POAs within one worker's share concurrently, or use all slots."""
        if self._slots is None:
            yield
        elif size <= self.worker_limit_bytes:
            # Take one slot before releasing the admission lock. A large
            # alignment holding that lock can drain the remaining slots.
            with large_alignment():
                self._slots.acquire()
            try:
                yield
            finally:
                self._slots.release()
        else:
            # A POA using the sample-wide budget must wait for every running
            # POA to finish before it can allocate memory.
            with large_alignment(), ExitStack() as slots:
                for _ in range(self._workers):
                    slots.enter_context(self._slots)
                yield


def set_worker_poa_budget(budget):
    global _worker_poa_budget
    previous = _worker_poa_budget
    _worker_poa_budget = budget
    return previous


def worker_poa_budget():
    return _worker_poa_budget
