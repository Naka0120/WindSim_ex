"""Japanese standard grid square codes (JIS X 0410) used by PLATEAU file names.

Third-level mesh: 30" latitude x 45" longitude (about 1 km).
"""

from __future__ import annotations

import math


def third_mesh(lat: float, lon: float) -> str:
    """8-digit third-level mesh code containing (lat, lon)."""
    p = math.floor(lat * 1.5)
    u = math.floor(lon - 100)
    a = lat * 1.5 - p                 # fraction of first-level (40') in latitude units
    q = math.floor(a * 8)
    v = math.floor((lon - 100 - u) * 8)
    r = math.floor((a * 8 - q) * 10)
    w = math.floor(((lon - 100 - u) * 8 - v) * 10)
    return f"{p:02d}{u:02d}{q}{v}{r}{w}"


def third_mesh_bounds(code: str) -> tuple[float, float, float, float]:
    """(lat_min, lon_min, lat_max, lon_max) of a third-level mesh."""
    p, u = int(code[0:2]), int(code[2:4])
    q, v, r, w = int(code[4]), int(code[5]), int(code[6]), int(code[7])
    lat0 = (p + q / 8 + r / 80) / 1.5
    lon0 = 100 + u + v / 8 + w / 80
    return lat0, lon0, lat0 + 1 / 120, lon0 + 1 / 80


def third_meshes_in_bbox(lat_min: float, lon_min: float, lat_max: float, lon_max: float) -> list[str]:
    """All third-level meshes intersecting the lon/lat bounding box."""
    codes: set[str] = set()
    dlat, dlon = 1 / 120, 1 / 80
    lat = lat_min
    while lat < lat_max + dlat:
        lon = lon_min
        while lon < lon_max + dlon:
            codes.add(third_mesh(min(lat, lat_max), min(lon, lon_max)))
            lon += dlon
        lat += dlat
    return sorted(codes)
