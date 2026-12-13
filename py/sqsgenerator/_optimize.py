import json
import warnings
from typing import Any, cast

from ._adapters import read as _read
from .core import (
    ConfigurationDoubleInteract,
    ConfigurationDoubleSplit,
    ConfigurationFloatInteract,
    ConfigurationFloatSplit,
    LogLevel,
    SqsCallback,
    SqsConfiguration,
    SqsResultSet,
    Structure,
)
from .core import (
    optimize as _optimize,
)

__all__ = ["optimize", "parse_config"]

# Maps the (prec, sublattice_mode) strings found in the configuration onto the
# matching validated configuration type. glaze parses every other enum/string
# field, so no further pre-parsing of the configuration is required here.
_CONFIGURATION_TYPES = {
    ("single", "interact"): ConfigurationFloatInteract,
    ("single", "split"): ConfigurationFloatSplit,
    ("double", "interact"): ConfigurationDoubleInteract,
    ("double", "split"): ConfigurationDoubleSplit,
}

_PARSED_TYPES = tuple(set(_CONFIGURATION_TYPES.values()))


def _preprocess_structure(structure_config: dict[str, Any]) -> dict[str, Any]:
    """
    Preprocess the structure configuration dictionary inplace.

    Args:
        structure_config (dict[str, Any]): The structure configuration dictionary containing
            information about the structure, such as lattice, coordinates, species, or a file path.

    Returns:
        dict[str, Any]: The updated structure configuration dictionary with processed structure data.
    """
    if structure_file_path := structure_config.get("file"):
        if (
            "lattice" in structure_config
            and "coords" in structure_config
            and "species" in structure_config
        ):
            warnings.warn(
                f"Structure data provided in both file and inline format. Using file data from {structure_file_path}.",
                UserWarning,
                stacklevel=2,
            )
        structure: Structure = _read(structure_file_path)
        structure_config["lattice"] = structure.lattice.tolist()
        structure_config["coords"] = structure.frac_coords.tolist()
        structure_config["species"] = structure.species

    return structure_config


def parse_config(
    config: dict[str, Any] | str, inplace: bool = False
) -> SqsConfiguration:
    """
    Parse the configuration dictionary into a SqsConfiguration object.

    Args:
        config (dict[str, Any]): Configuration dictionary.
        inplace (bool, optional): If `True`, return a modified version of the input dictionary.

    Returns:
        SqsConfiguration: Parsed configuration object.
    """
    if isinstance(config, str):
        config = json.loads(config)
    config = config.copy() if not inplace else config

    if structure_config := config.get("structure"):
        _preprocess_structure(structure_config)

    prec = str(config.get("prec", "double")).lower()
    mode = str(config.get("sublattice_mode", "interact")).lower()
    # The native parser requires sublattice_mode; default it to keep the simple case ergonomic.
    config["sublattice_mode"] = mode

    if (cls := _CONFIGURATION_TYPES.get((prec, mode))) is None:
        raise ValueError(
            f"Invalid (prec, sublattice_mode) combination: ({prec!r}, {mode!r})"
        )
    return cls.from_string(json.dumps(config))


def optimize(
    config: dict[str, Any] | SqsConfiguration | str,
    level: LogLevel = LogLevel.warn,
    callback: SqsCallback | None = None,
) -> SqsResultSet:
    """
    Optimize the SQS configuration based on the provided parameters.

    Args:
        config (dict[str, Any] | SqsConfiguration | str): The configuration data to optimize.
        level (LogLevel): The logging level for the optimization process. Defaults to `LogLevel.warn`.
        callback (SqsCallback | None): A callback function to monitor the optimization progress.
            It receives the current progress and a ``stop()`` callable that requests a graceful
            cancellation of the run. Defaults to `None`.

    Returns:
        SqsResultSet: The result of the optimization process.
    """
    c = config if isinstance(config, _PARSED_TYPES) else parse_config(config)
    # _core.optimize is typed to return object; it returns the SqsResultSet matching the config.
    return cast(SqsResultSet, _optimize(c, log_level=level, callback=callback))
