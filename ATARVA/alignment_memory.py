from contextlib import contextmanager, nullcontext
from multiprocessing import Array, Condition, Value
from time import monotonic

from psutil import Process


BYTES_PER_GB = 10**9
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
    """Coordinate abPOA memory reservations across one sample's workers.

    Each worker periodically publishes its resident set size (RSS) in bytes.
    This includes memory held by its read, locus, and SNP data. The sum of
    those samples is subtracted from ``limit_bytes`` to find the headroom
    available to POA. Reservations account for the estimated additional
    memory of alignments in progress.

    RSS samples can lag behind allocations, and shared pages can appear in
    more than one worker's sample. The budget guides POA decisions using
    estimates. The scheduler or operating system enforces actual RAM limits.
    """

    def __init__(self, limit_bytes, *, workers):
        self.limit_bytes = limit_bytes
        # One condition protects both counters and wakes workers when headroom
        # changes. Its reentrant lock also lets reserve() call refresh() while
        # holding the condition. The counters use that lock for synchronization.
        self._condition  = Condition()
        self._active_bytes   = Value('Q', 0, lock=False)
        self._resident_bytes = Array('Q', workers, lock=False)
        # Each worker creates its own process handle after it starts.
        self._process = None


    @contextmanager
    def track_worker(self, slot):
        """Publish this worker's RSS in its assigned slot while it runs."""
        self._slot = slot
        # psutil.Process() refers to the current, already-running worker by PID.
        # Its memory_info() reports RSS for the whole worker process.
        self._process = Process()
        self._next_refresh = 0
        try:
            self.refresh()
            yield
        finally:
            with self._condition:
                # Once the worker finishes, peers can reuse its share of the budget.
                self._resident_bytes[slot] = 0
                self._condition.notify_all()
            self._process = None


    def refresh(self, *, force=False):
        """Sample RSS at most once per second during read processing.

        POA reserves and releases memory using fresh samples. ``force`` skips
        the one-second interval for those calls.
        """
        if self._process is None:
            return
        now = monotonic() # returns a clock reading in seconds that never changes backwards even if the system clock is adjusted.
        if force or now >= self._next_refresh:
            resident = self._process.memory_info().rss
            with self._condition:
                if resident != self._resident_bytes[self._slot]:
                    self._resident_bytes[self._slot] = resident
                    self._condition.notify_all()
            self._next_refresh = now + 1


    def headroom(self):
        """Return the POA capacity left after worker RSS, before active reservations."""
        with self._condition:
            self.refresh(force=True)
            return self._headroom()

    def _headroom(self):
        return max(0, self.limit_bytes - sum(self._resident_bytes))


    @contextmanager
    def reserve(self, size):
        """Request ``size`` bytes of estimated memory for one POA alignment.

        Yield ``None`` after reserving the bytes. If the request exceeds the
        headroom left by worker RSS, yield that headroom (which can be zero)
        so the caller can report the effective limit and use median-length
        consensus. If active POA jobs are the only obstacle, wait for them.
        The caller releases its temporary aligner before leaving this context.
        """
        with self._condition:
            # Sampling before allocation keeps this job's POA memory out of RSS
            # while its separate reservation accounts for the estimate.
            self.refresh(force=True)
            while True:
                available = self._headroom()
                if size > available:
                    break
                if self._active_bytes.value + size <= available:
                    self._active_bytes.value += size
                    available = None
                    break
                # Wait releases the condition lock so peers can update RSS or
                # return reservations. Recheck both counters after waking.
                self._condition.wait()
        if available is not None:
            yield available
            return

        try:
            yield None
        finally:
            with self._condition:
                self._active_bytes.value -= size
                try:
                    # Publish post-POA RSS and return the reservation under the
                    # same lock so peers see both changes together.
                    self.refresh(force=True)
                finally:
                    self._condition.notify_all()


def set_worker_poa_budget(budget):
    global _worker_poa_budget
    previous = _worker_poa_budget
    _worker_poa_budget = budget
    return previous


def worker_poa_budget():
    return _worker_poa_budget
