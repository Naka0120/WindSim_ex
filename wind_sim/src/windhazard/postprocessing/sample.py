"""Read OpenFOAM surface samples and map them onto a common evaluation grid.

The evaluation grid is defined in the *local* frame (not the CFD frame), so
results for different wind directions share the same grid and can be combined
point by point (requirements §Module 5).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import shapely
from scipy.interpolate import griddata
from scipy.spatial import cKDTree

from ..cfd.abl import rotate_xy


class SampleError(RuntimeError):
    pass


def latest_time_dir(base: Path) -> Path:
    dirs = []
    for p in base.iterdir() if base.is_dir() else []:
        try:
            dirs.append((float(p.name), p))
        except ValueError:
            continue
    if not dirs:
        raise SampleError(f"no time directories under {base}")
    return max(dirs)[1]


def read_raw_surface(directory: Path) -> dict[str, np.ndarray]:
    """Read all raw surface files in a time directory into named columns.

    Handles both Foundation (one ``<surface>.xy`` with all fields) and ESI
    (``<field>_<surface>.raw`` per field) raw layouts. Column names come from
    the ``#`` header line.
    """
    cols: dict[str, np.ndarray] = {}
    files = sorted(p for p in directory.iterdir() if p.is_file())
    if not files:
        raise SampleError(f"no sample files in {directory}")
    for f in files:
        header: list[str] | None = None
        with open(f) as fh:
            for line in fh:
                if line.startswith("#"):
                    header = line[1:].split()
                else:
                    break
        data = np.loadtxt(f, comments="#", ndmin=2)
        if header is None or len(header) != data.shape[1]:
            raise SampleError(f"cannot interpret columns of {f} (header={header})")
        names = [h.replace("point_", "") for h in header]
        for name, col in zip(names, data.T):
            if name in cols and name in ("x", "y", "z"):
                if not np.allclose(cols[name], col):
                    raise SampleError(f"point coordinates differ between sample files in {directory}")
            cols[name] = col
    for req in ("x", "y", "z", "U_x", "U_y", "U_z"):
        if req not in cols:
            raise SampleError(f"sample is missing column {req}; got {sorted(cols)}")
    return cols


_SYMM = ("xx", "xy", "xz", "yy", "yz", "zz")


def speed_std_from_prime2mean(cols: dict[str, np.ndarray], mean: str, prime2mean: str) -> np.ndarray:
    """Standard deviation of the speed along the mean flow direction:
    sigma_V^2 = u_hat . R . u_hat with R = <u'u'> (symmTensor) and u_hat = UMean/|UMean|.
    Frame invariant, so it can be evaluated in the CFD frame."""
    try:
        u = np.column_stack([cols[f"{mean}_{c}"] for c in "xyz"])
        r = {c: cols[f"{prime2mean}_{c}"] for c in _SYMM}
    except KeyError as exc:
        raise SampleError(f"missing column {exc}; available: {sorted(cols)}") from exc
    R = np.empty((len(u), 3, 3))
    R[:, 0, 0], R[:, 1, 1], R[:, 2, 2] = r["xx"], r["yy"], r["zz"]
    R[:, 0, 1] = R[:, 1, 0] = r["xy"]
    R[:, 0, 2] = R[:, 2, 0] = r["xz"]
    R[:, 1, 2] = R[:, 2, 1] = r["yz"]
    mag = np.linalg.norm(u, axis=1)
    uh = u / np.where(mag > 1e-9, mag, 1.0)[:, None]
    var = np.einsum("ni,nij,nj->n", uh, R, uh)
    return np.sqrt(np.maximum(var, 0.0))


@dataclass
class EvalGrid:
    xmin: float
    ymin: float
    res: float
    nx: int
    ny: int

    @classmethod
    def from_bbox(cls, xmin: float, xmax: float, ymin: float, ymax: float, res: float) -> "EvalGrid":
        nx = int(round((xmax - xmin) / res))
        ny = int(round((ymax - ymin) / res))
        return cls(xmin, ymin, res, nx, ny)

    @property
    def xmax(self) -> float:
        return self.xmin + self.nx * self.res

    @property
    def ymax(self) -> float:
        return self.ymin + self.ny * self.res

    def centers(self) -> tuple[np.ndarray, np.ndarray]:
        x = self.xmin + self.res * (np.arange(self.nx) + 0.5)
        y = self.ymin + self.res * (np.arange(self.ny) + 0.5)
        return np.meshgrid(x, y)  # arrays (ny, nx), row 0 = southernmost


@dataclass
class SpeedField:
    grid: EvalGrid
    speed: np.ndarray          # V = |U| (3 components), NaN where masked
    ux: np.ndarray             # components in the local frame
    uy: np.ndarray
    uz: np.ndarray
    mask_building: np.ndarray  # True inside a building footprint
    n_samples: int
    extras: dict[str, np.ndarray] = field(default_factory=dict)  # extra scalars on the grid


def building_mask(grid: EvalGrid, footprints: list) -> np.ndarray:  # type: ignore[type-arg]
    X, Y = grid.centers()
    mask = np.zeros(X.shape, dtype=bool)
    for fp in footprints:
        mask |= shapely.contains_xy(fp, X, Y)
    return mask


def to_grid(cols: dict[str, np.ndarray], phi: float, grid: EvalGrid, footprints: list,  # type: ignore[type-arg]
            apply_mask: bool = True, vector: str = "U",
            extra: dict[str, np.ndarray] | None = None) -> SpeedField:
    """Interpolate the sampled ``vector`` field (and optional per-sample scalars) onto ``grid``."""
    for c in "xyz":
        if f"{vector}_{c}" not in cols:
            raise SampleError(f"sample has no {vector}_{c}; available: {sorted(cols)}")
    # CFD frame -> local frame (inverse rotation), for points and vectors
    x, y = rotate_xy(cols["x"], cols["y"], -phi)
    ux, uy = rotate_xy(cols[f"{vector}_x"], cols[f"{vector}_y"], -phi)
    uz = cols[f"{vector}_z"]
    X, Y = grid.centers()
    pts = np.column_stack([x, y])
    # the cutting plane contains duplicate points along cell faces; drop duplicates
    _, idx = np.unique(np.round(pts, 6), axis=0, return_index=True)
    pts, ux, uy, uz = pts[idx], ux[idx], uy[idx], uz[idx]
    out = []
    for comp in (ux, uy, uz):
        out.append(griddata(pts, comp, (X, Y), method="linear"))
    gux, guy, guz = out
    extras = {k: griddata(pts, np.asarray(v)[idx], (X, Y), method="linear") for k, v in (extra or {}).items()}
    speed = np.sqrt(gux**2 + guy**2 + guz**2)
    # Grid points far from every sample (outside the sampled plane) are invalid.
    # The tolerance follows the sample spacing (i.e. the local CFD cell size) so a
    # coarse mesh is not masked away; building interiors are removed by the
    # footprint mask below.
    tree = cKDTree(pts)
    nn, _ = tree.query(pts, k=2)
    spacing = float(np.percentile(nn[:, 1], 95))
    dist, _ = tree.query(np.column_stack([X.ravel(), Y.ravel()]))
    far = dist.reshape(X.shape) > max(2 * grid.res, 1.5 * spacing)
    mask_b = building_mask(grid, footprints)
    invalid = far | (mask_b if apply_mask else False)
    for arr in (speed, gux, guy, guz, *extras.values()):
        arr[invalid] = np.nan
    return SpeedField(grid, speed, gux, guy, guz, mask_b, int(len(pts)), extras)
