"""`windhazard fetch`: acquire input data for the configured data extent."""

from __future__ import annotations

from ..config import Config, ConfigError
from ..provenance import REPO_ROOT
from ..region.area import data_extent, evaluation_area, to_lonlat
from ..region.crs import LocalFrame
from ..region.meshcode import third_meshes_in_bbox


def fetch_for_config(cfg: Config, dry_run: bool = False) -> dict[str, object]:
    if not cfg.target.target_area_confirmed and not dry_run:
        raise ConfigError("target.target_area_confirmed is false: confirm the area before fetching data")
    src = (cfg.data_sources or {}).get("buildings") or {}
    if cfg.geometry.source_type != "PLATEAU":
        raise ConfigError(f"fetch supports geometry.source_type PLATEAU only (got {cfg.geometry.source_type})")
    for key in ("url", "local_dir"):
        if not src.get(key):
            raise ConfigError(f"data_sources.buildings.{key} is required for fetch")
    frame = LocalFrame.from_config(cfg)
    de_ll = to_lonlat(data_extent(cfg, evaluation_area(cfg, frame)), frame)
    lon0, lat0, lon1, lat1 = de_ll.bounds
    meshes = third_meshes_in_bbox(lat0, lon0, lat1, lon1)

    from .plateau import fetch_buildings

    return fetch_buildings(src["url"], meshes, REPO_ROOT / src["local_dir"], dry_run=dry_run)
