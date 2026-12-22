from collections.abc import Callable

from ._core import (
    Atom,
    ConfigurationDoubleInteract,
    ConfigurationDoubleSplit,
    ConfigurationFloatInteract,
    ConfigurationFloatSplit,
    ConfigurationInputDoubleInteract,
    ConfigurationInputDoubleSplit,
    ConfigurationInputFloatInteract,
    ConfigurationInputFloatSplit,
    LogLevel,
    PairSroParameter,
    Prec,
    Progress,
    SiteDouble,
    SiteFloat,
    SqsResultDoubleInteract,
    SqsResultDoubleSplit,
    SqsResultFloatInteract,
    SqsResultFloatSplit,
    SqsResultSetDoubleInteract,
    SqsResultSetDoubleSplit,
    SqsResultSetFloatInteract,
    SqsResultSetFloatSplit,
    Statistics,
    StructureDouble,
    StructureFloat,
    StructureFormat,
    SublatticeMode,
    TripletSroParameter,
    WireFormat,
    configuration_input_schema,
    optimize,
)
from ._core import (
    __build__ as __core__build__,
)

# nanobind's stub generator omits the __version__ dunder, so the generated stub lacks it.
from ._core import __version__ as __core__version__  # ty: ignore[missing-module-member]

__version__ = __core__version__

__build__ = __core__build__

Site = SiteFloat | SiteDouble
Structure = StructureFloat | StructureDouble
SqsConfigurationInput = (
    ConfigurationInputFloatInteract
    | ConfigurationInputFloatSplit
    | ConfigurationInputDoubleInteract
    | ConfigurationInputDoubleSplit
)
SqsConfiguration = (
    ConfigurationFloatInteract
    | ConfigurationFloatSplit
    | ConfigurationDoubleInteract
    | ConfigurationDoubleSplit
)
SqsResult = (
    SqsResultFloatInteract
    | SqsResultFloatSplit
    | SqsResultDoubleInteract
    | SqsResultDoubleSplit
)
SqsResultSet = (
    SqsResultSetFloatInteract
    | SqsResultSetFloatSplit
    | SqsResultSetDoubleInteract
    | SqsResultSetDoubleSplit
)

# The callback receives the live progress and a stop() to request graceful cancellation.
SqsCallback = Callable[[Progress, Callable[[], None]], None]

__all__ = [
    "Atom",
    "ConfigurationDoubleInteract",
    "ConfigurationDoubleSplit",
    "ConfigurationFloatInteract",
    "ConfigurationFloatSplit",
    "ConfigurationInputDoubleInteract",
    "ConfigurationInputDoubleSplit",
    "ConfigurationInputFloatInteract",
    "ConfigurationInputFloatSplit",
    "LogLevel",
    "PairSroParameter",
    "Prec",
    "Progress",
    "Site",
    "SiteDouble",
    "SiteFloat",
    "SqsCallback",
    "SqsConfiguration",
    "SqsConfigurationInput",
    "SqsResult",
    "SqsResultDoubleInteract",
    "SqsResultDoubleSplit",
    "SqsResultFloatInteract",
    "SqsResultFloatSplit",
    "SqsResultSet",
    "SqsResultSetDoubleInteract",
    "SqsResultSetDoubleSplit",
    "SqsResultSetFloatInteract",
    "SqsResultSetFloatSplit",
    "Statistics",
    "Structure",
    "StructureDouble",
    "StructureFloat",
    "StructureFormat",
    "SublatticeMode",
    "TripletSroParameter",
    "WireFormat",
    "__build__",
    "__version__",
    "configuration_input_schema",
    "optimize",
]
