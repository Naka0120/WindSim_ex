"""Combination of per-direction results (Phase 5; implemented and unit-tested only).

V_max(x, y) = max_i V_i(x, y) over the computed wind directions. This is the
maximum *mean* wind speed among steady RANS scenarios, not a peak gust.
"""

from __future__ import annotations

import numpy as np


def max_over_directions(speeds: list[np.ndarray], directions: list[float]) -> tuple[np.ndarray, np.ndarray]:
    """Return (V_max, direction_of_max). NaN where every direction is NaN."""
    if not speeds:
        raise ValueError("no fields to combine")
    shapes = {s.shape for s in speeds}
    if len(shapes) != 1:
        raise ValueError(f"fields must share the evaluation grid; got shapes {shapes}")
    if len(speeds) != len(directions):
        raise ValueError("speeds and directions length mismatch")
    stack = np.stack(speeds)
    all_nan = np.all(np.isnan(stack), axis=0)
    filled = np.where(np.isnan(stack), -np.inf, stack)
    idx = np.argmax(filled, axis=0)
    vmax = np.take_along_axis(filled, idx[None], axis=0)[0]
    vmax[all_nan] = np.nan
    dirs = np.asarray(directions, dtype=float)[idx]
    dirs[all_nan] = np.nan
    return vmax, dirs
