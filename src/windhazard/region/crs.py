"""Coordinate reference handling: geographic <-> projected <-> local model frame.

Local model frame = projected CRS translated so that ``model_origin`` is (0, 0).
Axes are *grid* east/north of the projected CRS (not true north). The meridian
convergence angle at the origin is recorded so that the difference between grid
north and true north is documented (|gamma| < ~2 deg within a UTM zone).
"""

from __future__ import annotations

from dataclasses import dataclass

from pyproj import CRS, Transformer
from pyproj.aoi import AreaOfInterest
from pyproj.database import query_utm_crs_info

from ..config import AUTO, Config, ConfigError


def auto_utm_crs(lat: float, lon: float) -> CRS:
    infos = query_utm_crs_info(
        datum_name="WGS 84",
        area_of_interest=AreaOfInterest(lon, lat, lon, lat),
    )
    if not infos:
        raise ConfigError(f"no UTM CRS found for lat={lat}, lon={lon}")
    return CRS.from_epsg(int(infos[0].code))


@dataclass(frozen=True)
class LocalFrame:
    crs: CRS
    origin_lat: float
    origin_lon: float
    origin_e: float
    origin_n: float
    grid_convergence_deg: float

    @classmethod
    def from_config(cls, cfg: Config) -> "LocalFrame":
        t = cfg.target
        if t.model_origin is not None:
            lat, lon = t.model_origin.lat, t.model_origin.lon
        elif t.center_lat is not None and t.center_lon is not None:
            lat, lon = t.center_lat, t.center_lon
        else:
            raise ConfigError("model_origin or center_lat/center_lon required for a geographic frame")
        crs = auto_utm_crs(lat, lon) if t.crs == AUTO else CRS.from_user_input(t.crs)
        if not crs.is_projected:
            raise ConfigError(f"CRS {crs.to_string()} is not projected (metres required)")
        unit = crs.axis_info[0].unit_name
        if unit not in ("metre", "meter"):
            raise ConfigError(f"CRS unit must be metre, got {unit}")
        fwd = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
        e, n = fwd.transform(lon, lat)
        from pyproj import Proj

        conv = Proj(crs).get_factors(lon, lat).meridian_convergence
        return cls(crs, lat, lon, e, n, float(conv))

    def local_to_projected(self, x: float, y: float) -> tuple[float, float]:
        return self.origin_e + x, self.origin_n + y

    def local_to_lonlat(self, x, y):  # type: ignore[no-untyped-def]
        inv = Transformer.from_crs(self.crs, "EPSG:4326", always_xy=True)
        return inv.transform(self.origin_e + x, self.origin_n + y)

    def lonlat_to_local(self, lon, lat):  # type: ignore[no-untyped-def]
        fwd = Transformer.from_crs("EPSG:4326", self.crs, always_xy=True)
        e, n = fwd.transform(lon, lat)
        return e - self.origin_e, n - self.origin_n

    def describe(self) -> dict[str, object]:
        return {
            "crs": self.crs.to_string(),
            "crs_name": self.crs.name,
            "origin_lat": self.origin_lat,
            "origin_lon": self.origin_lon,
            "origin_easting": self.origin_e,
            "origin_northing": self.origin_n,
            "grid_convergence_deg": self.grid_convergence_deg,
            "note": "local x/y = grid east/north of the projected CRS (not true north)",
        }
