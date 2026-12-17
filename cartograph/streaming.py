"""
cartograph.streaming - the lifecycle shared by the NDJSON streaming endpoints.

Each pooled streaming endpoint runs the same frame around its own work: start
a rolling pool, hand every finished job to the endpoint, stop if the client
has gone, turn an overloaded or timed-out pool into a terminal error frame,
and close the pool on every way out. That lifecycle lives here once, so a new
streaming endpoint cannot forget the `aclose()` (which leaks in-flight jobs)
or send a completion frame after an error frame.

What stays with the endpoint is everything that differs between them, which
is nearly everything else: `pull()` and its WAIT logic, the heavy function,
accumulation and reordering, when progress is reported and what it carries,
and the post-loop work and completion payload. A parameterised version of
those would be harder to read than the endpoints themselves.

No fastapi here: the endpoint passes its Request in, and only
`is_disconnected()` is called on it, and the endpoint wraps the result in its
own StreamingResponse.
"""

import json

from cartograph.config import log
from cartograph.concurrency import (
    HeavyOverloaded,
    HeavyTimeout,
    heavy_error_frame,
    rolling_heavy,
)


def ndjson_frame(frame):
    """One NDJSON line: the frame as JSON, then a newline."""
    return json.dumps(frame) + "\n"


async def release_after(token, lines):
    """
    Yield `lines`, then release the admission `token` (a StreamToken).

    The release sits in `finally`, so it happens on every way out: the stream
    ending, an exception, or the client closing this generator. `lines` is
    closed first, so its own `finally` (the rolling pool's aclose()) runs
    before the slot is handed to another run. The endpoint also releases
    from a BackgroundTask, for a response whose body is never iterated; the
    token's release() is idempotent, so the second call does nothing.
    """
    try:
        async for line in lines:
            yield line
    finally:
        try:
            await lines.aclose()
        finally:
            token.release()


async def heavy_ndjson(request, fn, pull, on_result, on_complete, label):
    """
    Run rolling_heavy(fn, pull) and yield its stream as NDJSON lines.

    on_result(item, result) is called for every finished job, in completion
    order, and returns the frames to send for it (an empty list, or a
    generator that yields nothing, sends none). After those frames have gone
    out the request is checked for disconnection; if the client has gone, the
    run logs f"Client disconnected, aborting {label}" and stops.

    on_complete(cancelled) is called once the loop ends, by the pool running
    out or by a disconnect, and returns the frames that close the stream: any
    final flush, then the completion frame. `cancelled` is True only for a
    disconnect.

    HeavyOverloaded or HeavyTimeout, from a job or from on_result, ends the
    stream with heavy_error_frame(exc) as its last line: on_complete is not
    called, so no flush and no completion frame follow it. The pool is
    closed on every exit path, including the client closing this generator.
    """
    cancelled = False
    jobs = rolling_heavy(fn, pull)
    try:
        async for item, result in jobs:
            for frame in on_result(item, result):
                yield ndjson_frame(frame)

            # Client closed the tab or hit Cancel — stop burning CPU. The
            # rolling pool's `finally` cancels whatever is still in flight.
            if await request.is_disconnected():
                log(f"Client disconnected, aborting {label}")
                cancelled = True
                break
    except (HeavyOverloaded, HeavyTimeout) as exc:
        yield heavy_error_frame(exc)
        return
    finally:
        await jobs.aclose()

    for frame in on_complete(cancelled):
        yield ndjson_frame(frame)
