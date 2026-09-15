"""Published-statistic vocabulary and comparison scales."""

from __future__ import annotations
from enum import StrEnum


class StatKind(StrEnum):
    QUANTILE = "quantile"
    MEAN = "mean"
    SD = "sd"
    SE = "se"
    CV = "cv"
    IQR = "iqr"
    RANGE = "range"
    MIN = "min"
    MAX = "max"


WIDTH_STATS = frozenset({StatKind.SD, StatKind.CV, StatKind.IQR, StatKind.RANGE})
SAMPLING_WIDTH_STATS = frozenset({StatKind.SE})
SCALE_STATS = WIDTH_STATS | SAMPLING_WIDTH_STATS
SUPPORTED_STATS = frozenset(
    {
        StatKind.QUANTILE,
        StatKind.MEAN,
        StatKind.SD,
        StatKind.SE,
        StatKind.IQR,
        StatKind.MIN,
        StatKind.MAX,
    }
)
TRANSFORMS = ("raw", "log", "asinh", "logit")
SCALE_BY_KIND = {
    "foldchange": "asinh",
    "ratio": "asinh",
    "concentration": "asinh",
    "density": "asinh",
    "count": "asinh",
    "time": "asinh",
    "fraction": "logit",
    "percentage": "logit",
}
LOGIT_KINDS = frozenset((k for k, v in SCALE_BY_KIND.items() if v == "logit"))
DEFAULT_SCALE = "raw"


def scale_for_kind(kind: str, stat: StatKind, table=None) -> str:
    if stat in SCALE_STATS:
        return "log"
    return (table if table is not None else SCALE_BY_KIND).get(kind, DEFAULT_SCALE)
