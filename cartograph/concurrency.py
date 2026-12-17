"""
cartograph.concurrency - the bounded execution service.

Every CPU-bound operation in the application runs here: RDKit conformer
generation, depiction and coupling, UMAP fitting, property calculation,
CairoSVG rasterisation and Pillow compositing. Nothing calls into those
libraries on the event loop, and nothing reaches them outside this pool, which
is what makes CARTOGRAPH_WORKERS mean something.

The one exception is 2D structure depiction for /mol_image, which runs on a
second, separate instance of the same executor, `light` (LIGHT_WORKERS,
LIGHT_MAX_QUEUE, LIGHT_TIMEOUT_SECONDS). A drawing takes milliseconds and the
structure gallery asks for up to a hundred at once; on the heavy pool they
queued behind conformer jobs taking tens of seconds, and filled the queue so a
PMI run was refused. Only depiction runs on `light`; anything slower belongs
on `heavy`.

Exports the executor instances as `heavy` and `light`, the `run_heavy`
coroutine every heavy call site uses, the two exception types (raised by both
pools), `stream_slots` (admission for the heavy streaming endpoints, refused
with StreamsFull, a HeavyOverloaded), and the response builders that turn them
into a 503, a 504 or an in-band NDJSON error frame. The exception handlers and
the /heavy_stats route stay in server.py, because they are route registrations.
"""

import asyncio
import json
import threading
from concurrent.futures import ThreadPoolExecutor

from fastapi.responses import JSONResponse

from cartograph.config import (
    HEAVY_WORKERS,
    HEAVY_MAX_QUEUE,
    HEAVY_MAX_STREAMS,
    HEAVY_TIMEOUT_SECONDS,
    LIGHT_WORKERS,
    LIGHT_MAX_QUEUE,
    LIGHT_TIMEOUT_SECONDS,
)


class HeavyOverloaded(Exception):
    """Raised when the wait queue is full. Answered as 503."""

    def __init__(self, queued, limit):
        super().__init__(f"{queued} jobs already queued (limit {limit})")
        self.queued = queued
        self.limit = limit


class StreamsFull(HeavyOverloaded):
    """Raised when every streaming-run slot is taken. A HeavyOverloaded, so
    the same handler answers it with a 503 and Retry-After."""

    def __init__(self, open_streams, limit):
        Exception.__init__(
            self, f"{open_streams} streaming runs already open (limit {limit})")
        self.queued = open_streams
        self.streams = open_streams
        self.limit = limit


class HeavyTimeout(Exception):
    """Raised when a job outlives its deadline. Answered as 504."""

    def __init__(self, seconds):
        super().__init__(f"exceeded the {seconds}s limit")
        self.seconds = seconds


class StreamToken:
    """One admitted streaming run. release() is idempotent: the endpoint
    calls it from the generator's `finally` and from a BackgroundTask, and
    only the first call frees the slot."""

    def __init__(self, slots):
        self._slots = slots
        self._released = False

    def release(self):
        self._slots._release(self)


class StreamSlots:
    """
    Admission for the heavy streaming endpoints.

    A stream sends 200 and its headers before any work runs, so it cannot
    answer overload with a status once it has started. Admission happens
    first instead: try_acquire() either hands out a token or returns None,
    and acquire() turns None into StreamsFull, which the HeavyOverloaded
    handler answers as a real 503. An admitted run's jobs skip the heavy
    queue cap (HeavyExecutor.run's `admitted`), so admission is what bounds
    them. A lock, not the event loop, guards the count, because Starlette
    runs a synchronous BackgroundTask on a worker thread.
    """

    def __init__(self, limit):
        self.limit = limit
        self.open = 0
        self.peak = 0
        self.rejected = 0
        self._lock = threading.Lock()

    def try_acquire(self):
        """A StreamToken if a slot is free, otherwise None."""
        with self._lock:
            if self.open >= self.limit:
                self.rejected += 1
                return None
            self.open += 1
            self.peak = max(self.peak, self.open)
            return StreamToken(self)

    def acquire(self):
        """A StreamToken, or StreamsFull if every slot is taken."""
        token = self.try_acquire()
        if token is None:
            raise StreamsFull(self.open, self.limit)
        return token

    def _release(self, token):
        with self._lock:
            if token._released:
                return
            token._released = True
            self.open -= 1


class HeavyExecutor:
    """
    The one place CPU-bound work runs.

    Everything that touches RDKit, UMAP, CairoSVG or Pillow goes through here,
    which is what makes CARTOGRAPH_WORKERS mean something. Two rules it enforces:

      * At most `workers` jobs execute at once. The semaphore and the pool are
        the same size, and a slot is held until the underlying future actually
        finishes — not until the caller stops waiting — so a timed-out job
        cannot let a replacement start alongside it.
      * At most `max_queue` callers wait. Past that, work is refused rather
        than accumulated.

    On cancellation: a job that has not started yet is genuinely cancelled. One
    already inside RDKit or CairoSVG is not — CPython cannot interrupt a
    running C++ call, and no portable mechanism exists. So a timeout or a
    client disconnect releases the *caller*; the worker finishes its current
    item and only then frees its slot. That is why calculate_pmi carries its
    own size guards (MAX_PMI_HEAVY_ATOMS, MAX_PMI_ROT_BONDS) and why the
    enumeration endpoints check for disconnection between batches rather than
    mid-call.
    """

    def __init__(self, workers, max_queue, default_timeout,
                 thread_name_prefix="heavy"):
        self.workers = workers
        self.max_queue = max_queue
        self.default_timeout = default_timeout

        self._pool = ThreadPoolExecutor(max_workers=workers,
                                        thread_name_prefix=thread_name_prefix)

        # The semaphore is created lazily, per event loop, rather than at
        # import time. An asyncio primitive binds to the loop that first uses
        # it, so one built at import would break the moment the app ran under
        # a different loop — a test harness, a TestClient portal alongside a
        # background loop, or a worker that restarts its loop. Production has
        # a single loop and takes the fast path on every call after the first.
        self._slots = None
        self._slots_loop = None

        # Counters. Only ever touched from the event loop thread, so plain
        # integers are safe without a lock.
        self.active = 0        # jobs executing right now
        self.queued = 0        # callers waiting for a slot
        self.peak_active = 0
        self.peak_queued = 0
        self.completed = 0
        self.rejected = 0
        self.timed_out = 0
        self.cancelled = 0

    def stats(self):
        return {
            "workers":     self.workers,
            "max_queue":   self.max_queue,
            "active":      self.active,
            "queued":      self.queued,
            "peak_active": self.peak_active,
            "peak_queued": self.peak_queued,
            "completed":   self.completed,
            "rejected":    self.rejected,
            "timed_out":   self.timed_out,
            "cancelled":   self.cancelled,
            "timeout_seconds": self.default_timeout,
        }

    def reset_peaks(self):
        self.peak_active = self.active
        self.peak_queued = self.queued

    def _slots_for_loop(self):
        """The semaphore belonging to the running loop, made on first use."""
        loop = asyncio.get_running_loop()
        if self._slots_loop is not loop:
            self._slots = asyncio.Semaphore(self.workers)
            self._slots_loop = loop
            # A different loop means nothing of ours is in flight on it.
            self.active = 0
            self.queued = 0
        return self._slots

    async def run(self, fn, *args, timeout=None, admitted=False):
        """
        Run `fn(*args)` on the heavy pool.

        Raises HeavyOverloaded if the queue is full and HeavyTimeout if the
        job outlives its deadline.

        `admitted=True` is for a job belonging to a streaming run that
        StreamSlots has already admitted: it skips the `max_queue` refusal,
        but still waits for a worker slot and still counts in `queued`.
        Admission bounds that work instead, at HEAVY_MAX_STREAMS runs of at
        most `width` jobs each (rolling_heavy).
        """
        deadline = self.default_timeout if timeout is None else timeout
        slots = self._slots_for_loop()
        loop = asyncio.get_running_loop()

        if not admitted and self.queued >= self.max_queue:
            self.rejected += 1
            raise HeavyOverloaded(self.queued, self.max_queue)

        self.queued += 1
        self.peak_queued = max(self.peak_queued, self.queued)
        try:
            await slots.acquire()
        except asyncio.CancelledError:
            # Cancelled while still waiting: nothing started, so this one is
            # genuinely cancelled rather than merely abandoned.
            self.cancelled += 1
            raise
        finally:
            self.queued -= 1

        future = loop.run_in_executor(self._pool, fn, *args)

        # The slot is released by the future's own completion, never by the
        # caller giving up. If it were released on timeout, a replacement job
        # would start while the abandoned one still held a pool thread and
        # `active` could exceed `workers`.
        self.active += 1
        self.peak_active = max(self.peak_active, self.active)

        def _release(_):
            self.active -= 1
            self.completed += 1
            slots.release()

        def _on_done(f):
            try:
                loop.call_soon_threadsafe(_release, f)
            except RuntimeError:
                pass        # loop already closed; nothing left to release into

        future.add_done_callback(_on_done)

        try:
            if deadline and deadline > 0:
                return await asyncio.wait_for(asyncio.shield(future), deadline)
            return await future
        except asyncio.TimeoutError:
            self.timed_out += 1
            raise HeavyTimeout(deadline)
        except asyncio.CancelledError:
            self.cancelled += 1
            raise


heavy = HeavyExecutor(HEAVY_WORKERS, HEAVY_MAX_QUEUE, HEAVY_TIMEOUT_SECONDS)

# Admission for the heavy streaming endpoints; see StreamSlots.
stream_slots = StreamSlots(HEAVY_MAX_STREAMS)

# 2D depiction only; see the module docstring.
light = HeavyExecutor(LIGHT_WORKERS, LIGHT_MAX_QUEUE, LIGHT_TIMEOUT_SECONDS,
                      thread_name_prefix="light")

# Kept as the name every call site already uses.
heavy_pool = heavy._pool


async def run_heavy(fn, *args, timeout=None):
    """Run a blocking CPU-bound function on the one bounded pool."""
    return await heavy.run(fn, *args, timeout=timeout)


# ── Rolling pool ─────────────────────────────────────────────────────
# Sentinels returned by a pull() that has nothing to start right now.
WAIT = object()   # pull(): nothing to start yet, but more may come later
DONE = object()   # pull(): nothing more will ever come
# Result: in place of a job's result when that one job outran its deadline.
TIMED_OUT = object()


async def rolling_heavy(fn, pull, width=HEAVY_WORKERS):
    """Keep up to `width` heavy.run(fn, item) jobs in flight.

    The alternative — start `width` jobs, wait for all of them, start the next
    `width` — makes every batch as slow as its slowest member, and leaves
    workers idle while one conformer generation finishes. Here a finished job
    is replaced immediately, so the pool stays full for as long as `pull()`
    has work.

    Jobs run with `admitted=True`: the caller is a streaming run StreamSlots
    has already admitted, so they skip the heavy queue cap. Admission bounds
    them instead, at HEAVY_MAX_STREAMS runs of at most `width` jobs each.

    pull() is called whenever a slot is free and returns the next item, WAIT, or
    DONE. Yields (item, result) in COMPLETION order. A job that outruns its
    deadline (HeavyTimeout) is a failure of that one item: it yields
    (item, TIMED_OUT) and the run carries on, so one slow molecule cannot end
    it. If any job raises anything else (e.g. HeavyOverloaded), all other
    in-flight jobs are cancelled and the exception propagates. If the consumer
    stops early (break, exception, client disconnect -> aclose()), in-flight
    jobs are cancelled in `finally`.

    Note the caveat in the HeavyExecutor docstring: a cancelled or timed-out
    job still occupies its worker until the running C++ call returns.
    Cancelling or timing out releases this caller, not the CPU.
    """
    running = {}          # task -> the item it was started with
    exhausted = False     # a pull() has returned DONE

    try:
        while True:
            # Refill: top the pool back up to `width` before waiting again.
            while not exhausted and len(running) < width:
                item = pull()
                if item is DONE:
                    exhausted = True
                    break
                if item is WAIT:
                    break
                running[asyncio.create_task(
                    heavy.run(fn, item, admitted=True))] = item
                # Yield to the loop between pulls so a long run of cheap pulls
                # cannot starve it.
                await asyncio.sleep(0)

            if not running:
                # Nothing in flight and nothing startable. Either the pulls are
                # exhausted, or pull() said WAIT with no job left to wait for —
                # a caller-side logic error. Exit rather than spin.
                return

            done, _ = await asyncio.wait(
                running, return_when=asyncio.FIRST_COMPLETED)

            # Yield every completed job before refilling, so the consumer can
            # update the state pull() reads (a rejection count, a results list)
            # before the next pull happens.
            for task in done:
                item = running.pop(task)
                try:
                    result = task.result()    # re-raises inside the job
                except HeavyTimeout:
                    result = TIMED_OUT
                yield item, result
    finally:
        pending = list(running)
        for task in pending:
            task.cancel()
        if pending:
            await asyncio.gather(*pending, return_exceptions=True)


def heavy_overload_response(exc):
    """Consistent 503 for a full queue, with a hint for when to retry."""
    if isinstance(exc, StreamsFull):
        return JSONResponse(
            status_code=503,
            content={
                "error": (f"Server busy: {exc.streams} runs already in "
                          f"progress (limit {exc.limit}). Retry shortly."),
                "streams": exc.streams,
                "stream_limit": exc.limit,
                "workers": HEAVY_WORKERS,
            },
            headers={"Retry-After": "5"},
        )
    return JSONResponse(
        status_code=503,
        content={
            "error": (f"Server busy: {exc.queued} jobs already queued "
                      f"(limit {exc.limit}). Retry shortly."),
            "queued": exc.queued,
            "queue_limit": exc.limit,
            "workers": HEAVY_WORKERS,
        },
        headers={"Retry-After": "5"},
    )


def heavy_timeout_response(exc):
    """Consistent 504 for a job that outran its deadline."""
    return JSONResponse(
        status_code=504,
        content={
            "error": f"Computation exceeded the {exc.seconds:g}s limit",
            "timeout_seconds": exc.seconds,
        },
    )


def heavy_error_frame(exc):
    """
    The NDJSON equivalent of the 503/504 above.

    A streaming endpoint has already sent 200 and its headers by the time it
    asks for a worker, so it cannot change the status. It emits a terminal
    error frame instead; the clients read `type` and surface `error`.
    """
    if isinstance(exc, HeavyOverloaded):
        detail = (f"Server busy: {exc.queued} jobs already queued "
                  f"(limit {exc.limit}). Retry shortly.")
        kind = "overloaded"
    else:
        detail = f"Computation exceeded the {exc.seconds:g}s limit"
        kind = "timeout"
    return json.dumps({"type": "error", "reason": kind, "error": detail}) + "\n"
