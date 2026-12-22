import os
from types import MappingProxyType
from typing import TextIO

import click

from ..core import LogLevel, WireFormat
from ._link import link as _link
from ._run import run_optimization
from ._schema import _MODE, _PREC, schema_json
from ._version import print_version, version_string

_LOG_LEVELS: MappingProxyType[str, LogLevel] = MappingProxyType(
    {
        "trace": LogLevel.trace,
        "debug": LogLevel.debug,
        "info": LogLevel.info,
        "warn": LogLevel.warn,
        "error": LogLevel.error,
    }
)


@click.group(
    help="A simple, fast and efficient tool to find optimized Special-Quasirandom-Structures (SQS)"
)
@click.version_option(
    prog_name="sqsgen", version=version_string(), message=print_version()
)
def cli() -> None:
    pass


@cli.command(name="run")
@click.option(
    "-l",
    "--log",
    type=click.Choice(list(_LOG_LEVELS.keys())),
    help="set the log value",
    default="warn",
    show_default=True,
)
@click.option(
    "-i",
    "--input",
    "_input",
    type=click.File(mode="r"),
    help="The configuration file to use",
    default="sqs.json",
    show_default=True,
)
@click.option(
    "-q",
    "--quiet",
    is_flag=True,
    default=False,
    help="Suppress progress bar and optimization info",
)
def run(_input: TextIO, log: str, quiet: bool) -> None:
    log_level = _LOG_LEVELS[log]
    if (
        result := run_optimization(_input.read(), log_level=log_level, quiet=quiet)
    ) is not None:
        path, _ = os.path.splitext(_input.name)
        with open(f"{path}.mpack", "wb") as output_file:
            output_file.write(result.dump(WireFormat.msgpack))


@cli.command(
    name="schema",
    help="print the JSON schema for a configuration file",
)
@click.option(
    "--prec",
    type=click.Choice(list(_PREC.keys())),
    default="double",
    show_default=True,
    help="the floating point precision of the configuration",
)
@click.option(
    "--mode",
    type=click.Choice(list(_MODE.keys())),
    default="interact",
    show_default=True,
    help="the sublattice mode of the configuration",
)
@click.option(
    "-o",
    "--output",
    type=click.File(mode="w"),
    default="-",
    help="write the schema to a file instead of stdout",
)
def schema(prec: str, mode: str, output: TextIO) -> None:
    output.write(schema_json(prec, mode))


@cli.command(
    name="link",
    help="create a shareable link for the configuration file on https://sqsgen.gehringer.tech",
)
@click.option(
    "-i",
    "--input",
    "_input",
    type=click.File(mode="r"),
    help="The configuration file to use",
    default="sqs.json",
    show_default=True,
)
@click.option(
    "--open",
    "open_in_browser",
    is_flag=True,
    default=False,
    help="Open the link in a web browser",
)
def link(_input: TextIO, open_in_browser: bool) -> None:
    _link(_input.read(), open_in_browser)
