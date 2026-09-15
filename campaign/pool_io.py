"""QSP pool CSV: natural units on disk, log units when read."""

from __future__ import annotations
from pathlib import Path
import numpy as np


def write_pool(path, theta, names) -> Path:
    P = len(names)
    body = np.column_stack([np.arange(theta.shape[0], dtype=np.int64), theta])
    np.savetxt(
        path,
        body,
        delimiter=",",
        header="sample_index," + ",".join(names),
        comments="",
        fmt=["%d"] + ["%.17g"] * P,
    )
    return Path(path)


def read_pool(path) -> tuple[np.ndarray, tuple[str, ...], np.ndarray]:
    path = Path(path)
    with path.open() as fh:
        header = fh.readline().strip().split(",")
    if not header or header[0] != "sample_index":
        raise ValueError(
            f"{path} does not start with a sample_index column, so it is not a pool this wrote (first field {header[:1]})."
        )
    names = tuple(header[1:])
    body = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    theta = body[:, 1:]
    if theta.shape[1] != len(names):
        raise ValueError(
            f"{path} has {theta.shape[1]} value columns against {len(names)} names in its header"
        )
    if not (theta > 0).all():
        bad = int((theta <= 0).sum())
        raise ValueError(
            f"{path} holds {bad} non-positive values, so it is not in the natural units write_pool writes. Reading it as such would take the log of a log."
        )
    return (np.log(theta), names, body[:, 0].astype(np.int64))
