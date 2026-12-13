import threading
from collections.abc import Callable
from typing import Any

import click

from .._optimize import optimize, parse_config
from ..core import LogLevel, Progress, SqsResultSet


def run_optimization(
    input_json: str, log_level: LogLevel = LogLevel.warn, quiet: bool = False
) -> SqsResultSet | None:
    """Run an optimization, rendering progress and stopping gracefully on Ctrl-C."""
    config = parse_config(input_json)

    stop_requested = threading.Event()
    finished = threading.Event()
    # The optimization runs on a worker thread so the main thread stays free to catch
    # KeyboardInterrupt; the callback (on the scheduler thread) forwards it via stop().
    bar: Any = None
    position = 0
    result: SqsResultSet | None = None

    def _callback(progress: Progress, stop: Callable[[], None]) -> None:
        nonlocal bar, position
        if stop_requested.is_set():
            stop()
            return
        if quiet:
            return
        if bar is None:
            bar = click.progressbar(
                length=progress.total, label="Optimizing", fill_char="█", empty_char=" "
            )
            bar.__enter__()
        if (delta := progress.done - position) > 0:
            bar.update(delta)
            position = progress.done

    def _optimize() -> None:
        nonlocal result
        result = optimize(config, level=log_level, callback=_callback)
        finished.set()

    thread = threading.Thread(target=_optimize)
    thread.start()
    try:
        while not finished.wait(timeout=0.1):
            pass
    except (KeyboardInterrupt, EOFError):
        stop_requested.set()
    finally:
        thread.join()
        if bar is not None:
            bar.__exit__(None, None, None)

    return result
