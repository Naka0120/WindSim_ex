"""Dispatch geometry sources to the common ``SiteModel``."""

from __future__ import annotations

from pathlib import Path

from ..config import FILE_SOURCES, Config, ConfigError
from ..provenance import REPO_ROOT
from ..region.crs import LocalFrame
from .model import SiteModel
from .primitives import build_site


def load_site(cfg: Config, frame: LocalFrame | None) -> tuple[SiteModel, dict[str, object]]:
    """Return the site model and source statistics (empty for config-defined boxes)."""
    if cfg.geometry.terrain != "flat":
        raise NotImplementedError("only flat terrain is implemented")
    if cfg.geometry.source_type not in FILE_SOURCES:
        return build_site(cfg.geometry), {}
    if frame is None:
        raise ConfigError("file-based geometry needs a geographic frame (target.center_lat/lon)")
    from ..region.area import data_extent, evaluation_area
    from .citygml import load_site as load_citygml

    src = (cfg.data_sources or {}).get("buildings") or {}
    d = Path(src["local_dir"])
    d = d if d.is_absolute() else REPO_ROOT / d
    files = sorted(d.glob("*_bldg_*.gml"))
    if not files:
        raise ConfigError(f"no building GML files in {d} (run `windhazard fetch -c <config>`)")
    keep = data_extent(cfg, evaluation_area(cfg, frame))
    site, stats = load_citygml(files, frame.lonlat_to_local, keep, cfg.geometry.citygml,
                               f"{cfg.geometry.source_type}:LOD{cfg.geometry.building_lod}")
    stats["source_dir"] = str(d.relative_to(REPO_ROOT)) if d.is_relative_to(REPO_ROOT) else str(d)
    stats["provenance_file"] = "provenance.json" if (d / "provenance.json").is_file() else None
    return site, stats
