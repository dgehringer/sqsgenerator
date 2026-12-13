import threading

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
    state: dict[str, object] = {"bar": None, "pos": 0, "result": None}

    def _callback(progress: Progress, stop) -> None:
        if stop_requested.is_set():
            stop()
            return
        if quiet:
            return
        if state["bar"] is None:
            bar = click.progressbar(
                length=progress.total, label="Optimizing", fill_char="█", empty_char=" "
            )
            bar.__enter__()
            state["bar"] = bar
        if (delta := progress.done - state["pos"]) > 0:
            state["bar"].update(delta)
            state["pos"] = progress.done

    def _optimize() -> None:
        state["result"] = optimize(config, level=log_level, callback=_callback)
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
        if state["bar"] is not None:
            state["bar"].__exit__(None, None, None)

    return state["result"]
