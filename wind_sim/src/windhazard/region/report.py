"""`windhazard region`: export and preview the evaluation area / data extent."""

from __future__ import annotations

from pathlib import Path

from ..config import Config
from ..provenance import REPO_ROOT
from .area import data_extent, evaluation_area, to_lonlat, write_areas_geojson
from .crs import LocalFrame
from .meshcode import third_meshes_in_bbox


def region_report(cfg: Config, basemap: bool = True) -> dict[str, object]:
    frame = LocalFrame.from_config(cfg)
    ea = evaluation_area(cfg, frame)
    de = data_extent(cfg, ea)
    name = cfg.target.region_name or "region"
    gj = REPO_ROOT / "data" / "regions" / f"{name}_areas.geojson"
    write_areas_geojson(gj, cfg, frame, {"evaluation_area": ea, "data_extent": de})

    ea_ll, de_ll = to_lonlat(ea, frame), to_lonlat(de, frame)
    lon0, lat0, lon1, lat1 = de_ll.bounds
    meshes = third_meshes_in_bbox(lat0, lon0, lat1, lon1)
    png = REPO_ROOT / "outputs" / "maps" / f"{name}_areas.png"
    site = None
    bstats: dict[str, object] | None = None
    from ..config import FILE_SOURCES

    if cfg.geometry.source_type in FILE_SOURCES:
        try:
            from ..geometry.loader import load_site

            site, bstats = load_site(cfg, frame)
        except Exception as exc:  # data not fetched yet: preview without buildings
            bstats = {"not_loaded": str(exc)}
    _preview(png, cfg, ea_ll, de_ll, basemap, site, frame)

    def corners(p):  # type: ignore[no-untyped-def]
        return [[round(x, 6), round(y, 6)] for x, y in list(p.exterior.coords)[:-1]]

    minx, miny, maxx, maxy = ea.bounds
    return {
        "region": name,
        "confirmed": cfg.target.target_area_confirmed,
        "crs": frame.crs.to_string(),
        "grid_convergence_deg": round(frame.grid_convergence_deg, 4),
        "evaluation_area": {"width_ew_m": maxx - minx, "width_ns_m": maxy - miny,
                            "corners_lonlat": corners(ea_ll)},
        "data_extent": {"buffer_m": cfg.target.data_extent_buffer_m, "corners_lonlat": corners(de_ll)},
        "third_meshes_in_data_extent": meshes,
        "files": {"geojson": str(gj.relative_to(REPO_ROOT)), "preview_png": str(png.relative_to(REPO_ROOT))},
        "buildings": bstats,
        "note": "CFD domain is sized separately (domain.* x building height, per wind direction)",
    }


def _preview(path: Path, cfg: Config, ea_ll, de_ll, basemap: bool, site=None, frame=None) -> None:  # type: ignore[no-untyped-def]
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ..visualization.basemap import ATTRIBUTION, fetch_mosaic
    from .meshcode import third_mesh_bounds, third_meshes_in_bbox

    plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]
    lon0, lat0, lon1, lat1 = de_ll.bounds
    pad_lon, pad_lat = (lon1 - lon0) * 0.08, (lat1 - lat0) * 0.08
    view = (lon0 - pad_lon, lat0 - pad_lat, lon1 + pad_lon, lat1 + pad_lat)
    fig, ax = plt.subplots(figsize=(9, 9), dpi=150)
    if basemap:
        img, ext = fetch_mosaic(*view, z=16, cache=REPO_ROOT / "data" / "raw" / "tiles")
        ax.imshow(img, extent=ext, interpolation="bilinear")
    for code in third_meshes_in_bbox(lat0, lon0, lat1, lon1):
        a, b, c, d = third_mesh_bounds(code)
        ax.plot([b, d, d, b, b], [a, a, c, c, a], color="0.4", lw=0.7, ls=":")
        ax.text(b + 0.0005, c - 0.0012, code, fontsize=7, color="0.3", clip_on=True)
    if site is not None and not site.is_empty:
        import numpy as np
        from matplotlib.collections import PolyCollection
        from matplotlib.colors import BoundaryNorm

        polys, hs = [], []
        for b in site.buildings:
            lon, lat = frame.local_to_lonlat(*np.asarray(b.footprint.exterior.xy, dtype=float))
            polys.append(np.column_stack([lon, lat]))
            hs.append(b.height)
        bounds = [0, 5, 10, 20, 40, 60, 100, 160]
        pc = PolyCollection(polys, array=np.asarray(hs), cmap="viridis",
                            norm=BoundaryNorm(bounds, 256), edgecolor="k", linewidths=0.15, alpha=0.85)
        ax.add_collection(pc)
        cb = fig.colorbar(pc, ax=ax, shrink=0.6, pad=0.02)
        cb.set_label("建物高さ [m] (PLATEAU LOD1)")
    x, y = de_ll.exterior.xy
    ax.plot(x, y, color="tab:blue", lw=1.5, ls="--",
            label=f"入力データ取得範囲 (評価範囲 + {cfg.target.data_extent_buffer_m:g} m)")
    x, y = ea_ll.exterior.xy
    ax.plot(x, y, color="tab:red", lw=2.2, label="評価範囲")
    ax.plot([cfg.target.center_lon], [cfg.target.center_lat], "r+", ms=12, mew=2, label="中心")
    ax.set_xlim(view[0], view[2])
    ax.set_ylim(view[1], view[3])
    ax.set_aspect(1 / __import__("math").cos(__import__("math").radians((lat0 + lat1) / 2)))
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.set_xlabel("経度 [°]")
    ax.set_ylabel("緯度 [°]")
    status = "確認済み" if cfg.target.target_area_confirmed else "未確認（仮）"
    ta = cfg.target.target_area
    ax.set_title(f"{cfg.target.region_name} 評価範囲 {ta.width_ew_m:g} m × {ta.width_ns_m:g} m ({status})"  # type: ignore[union-attr]
                 if ta is not None and ta.type == "center_rect" else f"{cfg.target.region_name} 評価範囲 ({status})")
    ax.legend(loc="lower left", fontsize=8, framealpha=0.9)
    note = "点線: 3次メッシュ (PLATEAU のファイル単位)"
    fig.text(0.01, 0.005, f"{ATTRIBUTION}  /  {note}" if basemap else note, fontsize=7)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
