from ..core import Prec, SublatticeMode, configuration_input_schema

_PREC = {"single": Prec.single, "double": Prec.double}
_MODE = {"interact": SublatticeMode.interact, "split": SublatticeMode.split}


def schema_json(prec: str = "double", sublattice_mode: str = "interact") -> str:
    """Return the JSON schema for a configuration of the given precision and sublattice mode."""
    return configuration_input_schema(_PREC[prec], _MODE[sublattice_mode])
