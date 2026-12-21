# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0

"""Shared cooperative asyncio helpers for primer designers."""

from __future__ import annotations

import asyncio
import math
import time
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import threading
    from collections.abc import Iterator

ASYNC_YIELD_SLEEP_SECONDS = 0.001
DEFAULT_ASYNC_YIELD_INTERVAL = 0.02


def validate_yield_interval(yield_interval: float) -> None:
    """Validate that ``yield_interval`` is finite and non-negative."""
    if (
        isinstance(yield_interval, bool)
        or not math.isfinite(yield_interval)
        or yield_interval < 0
    ):
        raise ValueError("yield_interval must be finite and non-negative.")


async def run_cooperative_analysis(
    steps: Iterator[tuple[int, int]],
    *,
    cancel_event: threading.Event | None,
    yield_interval: float,
) -> None:
    """Consume a ``(done, total)`` step iterator, yielding periodically.

    Yields once before starting work (unless already cancelled) and again
    whenever ``yield_interval`` seconds have elapsed between yielded
    checkpoints (including chunked template searches while ``done < total``)
    so single-threaded runtimes (such as Pyodide / WebAssembly) can flush UI
    updates and handle abort events without spawning OS threads.
    """
    if cancel_event is None or not cancel_event.is_set():
        await asyncio.sleep(ASYNC_YIELD_SLEEP_SECONDS)
    last_yield = time.monotonic()
    for done, total in steps:
        if done < total and (cancel_event is None or not cancel_event.is_set()):
            now = time.monotonic()
            if now - last_yield >= yield_interval:
                await asyncio.sleep(ASYNC_YIELD_SLEEP_SECONDS)
                last_yield = time.monotonic()
