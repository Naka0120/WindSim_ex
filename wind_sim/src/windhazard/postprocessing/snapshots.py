"""Statistics of the wind speed over saved surface snapshots (iteration snapshots of a steady run).

Used when a steady RANS run does not converge and the evaluation-plane samples were written
every N iterations: the mean and spread of the speed |U| over those snapshots. The snapshots
are SIMPLE iterations (pseudo-time), so the statistics are NOT physical time averages, and
snapshots every N iterations cannot resolve oscillations shorter than about 2N iterations
(check the sampling with per-iteration probes, see :func:`subsample_std_ratio`).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .sample import SampleError, read_raw_surface


@dataclass
class SnapshotStats:
    times: list[int]            # snapshot iterations used
    cols: dict[str, np.ndarray]  # sample coordinates x, y, z (CFD frame) and mean vector U_x/U_y/U_z
    v_mean: np.ndarray          # mean of |U| over the snapshots
    v_std: np.ndarray           # population std of |U| over the snapshots
    v_mean_first: np.ndarray    # mean of |U| over the first half of the snapshots
    v_mean_second: np.ndarray   # ... and over the second half
    split_time: int             # last iteration of the first half


def snapshot_times(base: Path, start: int, end: int) -> list[int]:
    """Iterations start <= t <= end that have a snapshot directory under ``base``."""
    out = []
    for p in base.iterdir() if base.is_dir() else []:
        try:
            t = float(p.name)
        except ValueError:
            continue
        if t.is_integer() and start <= t <= end:
            out.append(int(t))
    return sorted(out)


def snapshot_speed_stats(base: Path, start: int, end: int, min_snapshots: int = 4) -> SnapshotStats:
    """Mean / std of |U| per sample point over the snapshots in [start, end].

    All snapshots must share the sample points (same mesh); otherwise SampleError.
    The halves are split by snapshot count (first ceil(n/2) vs the rest)."""
    times = snapshot_times(base, start, end)
    if len(times) < min_snapshots:
        raise SampleError(f"only {len(times)} snapshots in [{start}, {end}] under {base} (need >= {min_snapshots})")
    ref: dict[str, np.ndarray] | None = None
    speeds, vecs = [], []
    for t in times:
        c = read_raw_surface(base / str(t))
        if ref is None:
            ref = c
        elif c["x"].shape != ref["x"].shape or not all(np.array_equal(c[k], ref[k]) for k in "xyz"):
            raise SampleError(f"sample points of snapshot {t} differ from {times[0]} (mesh changed?)")
        u = np.column_stack([c["U_x"], c["U_y"], c["U_z"]])
        vecs.append(u)
        speeds.append(np.linalg.norm(u, axis=1))
    assert ref is not None
    V = np.array(speeds)
    h = (len(times) + 1) // 2
    um = np.mean(vecs, axis=0)
    cols = {"x": ref["x"], "y": ref["y"], "z": ref["z"], "U_x": um[:, 0], "U_y": um[:, 1], "U_z": um[:, 2]}
    return SnapshotStats(times, cols, V.mean(0), V.std(0), V[:h].mean(0), V[h:].mean(0), times[h - 1])


def subsample_std_ratio(series: np.ndarray, step: int, offset: int = 0) -> np.ndarray:
    """For per-iteration series (n_iter, n_points): std of every ``step``-th value divided by
    the std of all values, per point. < 1 means the snapshot spacing under-samples the spread."""
    full = series.std(axis=0)
    sub = series[offset::step].std(axis=0)
    return np.where(full > 0, sub / np.where(full > 0, full, 1.0), np.nan)
