"""Module 6: map output (PNG / CSV / GeoTIFF)."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from ..cfd.abl import direction_label, flow_vector  # noqa: E402
from ..postprocessing.sample import EvalGrid  # noqa: E402
from ..region.crs import LocalFrame  # noqa: E402

DISCLAIMER = (
    "Scenario: reference wind speed {uref:g} m/s at {zref:g} m. Steady RANS (k-epsilon) CFD; "
    "mean wind speed, NOT peak gust. Not validated against observations/wind tunnel - reference only. "
    "Values within a few metres of building corners/sides are grid-dependent (larger uncertainty)."
)


def _info_row(fig: plt.Figure, ax_info: plt.Axes, direction: float | None,
              handles: list[object] | None) -> None:
    """Row below the map (outside the plotted area): wind-direction arrow and legend."""
    ax_info.axis("off")
    if direction is not None:
        fx, fy = flow_vector(direction)
        comp = ax_info.inset_axes((0.0, 0.0, 0.09, 1.0))
        comp.set_xlim(-1.3, 1.3); comp.set_ylim(-1.3, 1.3); comp.set_aspect("equal"); comp.axis("off")
        comp.annotate("", xy=(0.9 * fx, 0.9 * fy), xytext=(-0.9 * fx, -0.9 * fy),
                      arrowprops=dict(arrowstyle="-|>", color="k", lw=2))
        ax_info.text(0.10, 0.5, f"wind from {direction:g}° ({direction_label(direction)})\n"
                     "(arrow = flow direction, map north up)", transform=ax_info.transAxes,
                     va="center", fontsize=8)
    if handles:
        ax_info.legend(handles=handles, loc="center left", bbox_to_anchor=(0.36, 0.5), fontsize=8,
                       frameon=True, handlelength=3, handleheight=1.6)


def _caution_overlay(ax: plt.Axes, grid: EvalGrid, mask: np.ndarray) -> int:
    """Hatched caution area, visible on any colour: dense black and white crossing hatches and a
    white/black double outline. Each connected caution area is also circled in red (minimum
    radius 3 % of the map width) so that small areas stay visible. Returns the number of areas."""
    from matplotlib.patches import Circle
    from scipy import ndimage

    X, Y = grid.centers()
    m = mask.astype(float)
    with matplotlib.rc_context({"hatch.linewidth": 1.2}):
        for hatch, col in (("//////", "black"), ("\\\\\\\\\\\\", "white")):
            cs = ax.contourf(X, Y, m, levels=[0.5, 1.5], colors="none", hatches=[hatch])
            cs.set_edgecolor(col)
            cs.set_linewidth(0.0)
    ax.contour(X, Y, m, levels=[0.5], colors="white", linewidths=2.2)
    ax.contour(X, Y, m, levels=[0.5], colors="black", linewidths=0.9)
    lab, n = ndimage.label(mask)
    rmin = 0.03 * (grid.xmax - grid.xmin)
    for i in range(1, n + 1):
        sel = lab == i
        cx, cy = X[sel].mean(), Y[sel].mean()
        r = max(rmin, float(np.hypot(X[sel] - cx, Y[sel] - cy).max()) + 2 * grid.res)
        ax.add_patch(Circle((cx, cy), r, fill=False, edgecolor="red", linewidth=1.8))
    return n


def _circle_handle() -> object:
    from matplotlib.lines import Line2D

    return Line2D([], [], ls="", marker="o", ms=12, mfc="none", mec="red", mew=1.8,
                  label="red circle: location of a caution area (marker only; extent = hatched part)")


def caution_legend_handle(threshold: float, label: str | None = None) -> object:
    from matplotlib.patches import Patch

    return Patch(facecolor="0.85", edgecolor="black", hatch="////",
                 label=label or (f"Caution (low confidence): iteration std of |U|, σ_V > {threshold:g} m/s\n"
                                 "= spread over solver iterations (pseudo-time); not turbulence, not gusts"))


def _map_figure(grid: EvalGrid) -> tuple[plt.Figure, plt.Axes, plt.Axes]:
    h_map = 10 * grid.ny / grid.nx * 0.85
    fig, (ax, ax_info) = plt.subplots(2, 1, figsize=(10, h_map + 2.4), dpi=150,
                                      gridspec_kw={"height_ratios": [h_map, 0.9]})
    return fig, ax, ax_info


def _finish(fig: plt.Figure, ax: plt.Axes, title: str, uref: float, zref: float, path: Path) -> None:
    import textwrap

    ax.set_xlabel("x (grid east) [m]")
    ax.set_ylabel("y (grid north) [m]")
    ax.set_aspect("equal")
    ax.set_title("\n".join(textwrap.wrap(title, 90)), fontsize=10)
    fig.text(0.01, 0.005, DISCLAIMER.format(uref=uref, zref=zref), fontsize=7, wrap=True)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def _buildings(ax: plt.Axes, footprints: list, face: str = "0.6") -> None:  # type: ignore[type-arg]
    for fp in footprints:
        xs, ys = fp.exterior.xy
        ax.fill(xs, ys, facecolor=face, edgecolor="k", linewidth=0.8, label="_building")


def write_png(path: Path, grid: EvalGrid, speed: np.ndarray, footprints: list, *,  # type: ignore[type-arg]
              title: str, uref: float, zref: float, eval_h: float, direction: float | None,
              cmap: str = "viridis", vmax: float | None = None, label: str | None = None,
              hatch_mask: np.ndarray | None = None, hatch_label: str | None = None,
              caution_threshold: float | None = None) -> None:
    """Map of a speed-like field. ``hatch_mask`` marks the caution area (legend text
    ``hatch_label`` or the standard σ_V text for ``caution_threshold``). The wind arrow and the
    legend are drawn in a row below the map, never on top of it."""
    fig, ax, ax_info = _map_figure(grid)
    vmax = vmax or float(np.nanmax(speed))
    im = ax.imshow(speed, origin="lower", extent=(grid.xmin, grid.xmax, grid.ymin, grid.ymax),
                   cmap=cmap, vmin=0.0, vmax=vmax, interpolation="nearest")
    handles = []
    if hatch_mask is not None:
        n_areas = _caution_overlay(ax, grid, hatch_mask) if hatch_mask.any() else 0
        n = int(hatch_mask.sum())
        lab = hatch_label or (caution_legend_handle(caution_threshold).get_label() if caution_threshold else
                              "caution area")
        handles.append(caution_legend_handle(caution_threshold or 0.0, f"{lab}\n[{n} grid points, "
                                             f"{n * grid.res ** 2:g} m², {n_areas} area(s)]"))
        if n_areas:
            handles.append(_circle_handle())
    _buildings(ax, footprints)
    ax.set_xlim(grid.xmin, grid.xmax)
    ax.set_ylim(grid.ymin, grid.ymax)
    cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
    cb.set_label(label or f"Mean wind speed V [m/s] at {eval_h:g} m above ground")
    _info_row(fig, ax_info, direction, handles)
    _finish(fig, ax, title, uref, zref, path)


def write_flag_png(path: Path, grid: EvalGrid, flag: np.ndarray, valid: np.ndarray, footprints: list, *,  # type: ignore[type-arg]
                   title: str, uref: float, zref: float, direction: float | None, threshold: float) -> None:
    """Caution area alone: flagged grid points (σ_V > threshold) over the valid evaluation area."""
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    fig, ax, ax_info = _map_figure(grid)
    cat = np.where(~valid, np.nan, np.where(flag & valid, 1.0, 0.0))
    ax.imshow(cat, origin="lower", extent=(grid.xmin, grid.xmax, grid.ymin, grid.ymax),
              cmap=ListedColormap(["#e6e6e6", "#d62728"]), vmin=0, vmax=1, interpolation="nearest")
    n_areas = _caution_overlay(ax, grid, flag & valid) if (flag & valid).any() else 0
    _buildings(ax, footprints, face="0.45")
    n, nv = int((flag & valid).sum()), int(valid.sum())
    handles = [Patch(facecolor="#d62728", edgecolor="black", hatch="////",
                     label=f"Caution (low confidence): σ_V > {threshold:g} m/s  "
                           f"({n} of {nv} points, {n * grid.res ** 2:g} m², {100 * n / max(nv, 1):.2f}%)"),
               Patch(facecolor="#e6e6e6", edgecolor="0.5", label=f"σ_V <= {threshold:g} m/s"),
               Patch(facecolor="0.45", edgecolor="k", label="building")]
    if n_areas:
        handles.insert(1, _circle_handle())
    ax.set_xlim(grid.xmin, grid.xmax); ax.set_ylim(grid.ymin, grid.ymax)
    _info_row(fig, ax_info, direction, handles)
    _finish(fig, ax, title, uref, zref, path)


def write_monitor_png(path: Path, plan: object, site: object, ea: object, direction: float, *, title: str) -> None:
    """Monitor point layout (local frame): buildings, evaluation area, points by category."""
    from matplotlib.lines import Line2D

    fig, ax = plt.subplots(figsize=(10, 10), dpi=120)
    _buildings(ax, site.footprints(), face="0.75")  # type: ignore[attr-defined]
    ex, ey = ea.exterior.xy  # type: ignore[attr-defined]
    ax.plot(ex, ey, "k--", lw=1)
    cats = sorted({p.category for p in plan.points})  # type: ignore[attr-defined]
    colors = dict(zip(cats, plt.get_cmap("tab10").colors))
    seen = set()
    for p in plan.points:  # type: ignore[attr-defined]
        key = (p.x, p.y)
        if key in seen:
            continue
        seen.add(key)
        ax.plot(p.x, p.y, "o" if p.inside_evaluation_area else "^", ms=6, mfc=colors[p.category], mec="k", mew=0.5)
    fx, fy = flow_vector(direction)
    x0, y0, x1, y1 = ax.get_xlim()[0], ax.get_ylim()[0], ax.get_xlim()[1], ax.get_ylim()[1]
    L = 0.08 * (x1 - x0)
    ax.annotate("", xy=(x0 + 0.08 * (x1 - x0) + fx * L, y1 + 0.06 * (y1 - y0) + fy * L),
                xytext=(x0 + 0.08 * (x1 - x0), y1 + 0.06 * (y1 - y0)), annotation_clip=False,
                arrowprops=dict(arrowstyle="-|>", color="k", lw=2))
    handles = [Line2D([], [], ls="", marker="o", mfc=colors[c], mec="k", label=c) for c in cats]
    handles += [Line2D([], [], ls="", marker="o", mfc="w", mec="k", label="inside evaluation area"),
                Line2D([], [], ls="", marker="^", mfc="w", mec="k", label="outside (tall buildings)"),
                Line2D([], [], ls="--", color="k", label="evaluation area")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
    ax.set_aspect("equal"); ax.set_xlabel("x (east) [m]"); ax.set_ylabel("y (north) [m]")
    ax.set_title(f"{title}\n{len(plan.points)} points (all heights), {len(seen)} locations; "  # type: ignore[attr-defined]
                 f"wind from {direction:g}° (arrow above the plot)", fontsize=10)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def write_csv(path: Path, grid: EvalGrid, fields: dict[str, np.ndarray], frame: LocalFrame | None) -> None:
    X, Y = grid.centers()
    header = ["x_local_m", "y_local_m"]
    extra: list[np.ndarray] = []
    if frame is not None:
        lon, lat = frame.local_to_lonlat(X.ravel(), Y.ravel())
        header += ["easting_m", "northing_m", "lon", "lat"]
        extra = [X.ravel() + frame.origin_e, Y.ravel() + frame.origin_n, np.asarray(lon), np.asarray(lat)]
    header += list(fields)
    cols = [X.ravel(), Y.ravel(), *extra, *(f.ravel() for f in fields.values())]
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for row in zip(*cols):
            w.writerow(["" if (isinstance(v, float) and math.isnan(v)) else f"{v:.6g}" for v in row])


def write_geotiff(path: Path, grid: EvalGrid, speed: np.ndarray, frame: LocalFrame, tags: dict[str, object],
                  extra_bands: dict[str, np.ndarray] | None = None) -> None:
    """Band 1 = mean wind speed; optional extra bands (e.g. sigma_V, unsteady flag)."""
    import rasterio
    from rasterio.transform import from_origin

    bands = {"mean_wind_speed_m_s": speed, **(extra_bands or {})}
    e0, n0 = frame.local_to_projected(grid.xmin, grid.ymax)
    transform = from_origin(e0, n0, grid.res, grid.res)
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(
        path, "w", driver="GTiff", height=grid.ny, width=grid.nx, count=len(bands), dtype="float32",
        crs=frame.crs.to_wkt(), transform=transform, nodata=np.nan, compress="deflate",
    ) as dst:
        for i, (name, arr) in enumerate(bands.items(), start=1):
            dst.write(np.flipud(arr).astype("float32"), i)  # row 0 = north
            dst.set_band_description(i, name)
        dst.update_tags(**{k: json.dumps(v) if not isinstance(v, str) else v for k, v in tags.items()})
