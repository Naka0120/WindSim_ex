"""Background map tiles for area preview figures.

Uses GSI (国土地理院) standard tiles. Attribution "地理院タイル" is required
when the figure is shown. Tiles are cached under data/raw/tiles (not in git).
Only tile coordinates are sent to the tile server.
"""

from __future__ import annotations

import io
import math
import urllib.request
from pathlib import Path

import numpy as np

GSI_URL = "https://cyberjapandata.gsi.go.jp/xyz/std/{z}/{x}/{y}.png"
ATTRIBUTION = "背景: 地理院タイル (標準地図) https://maps.gsi.go.jp/development/ichiran.html"


def lonlat_to_tile(lon: float, lat: float, z: int) -> tuple[float, float]:
    n = 2**z
    x = (lon + 180) / 360 * n
    y = (1 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2 * n
    return x, y


def tile_to_lonlat(x: float, y: float, z: int) -> tuple[float, float]:
    n = 2**z
    lon = x / n * 360 - 180
    lat = math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * y / n))))
    return lon, lat


def fetch_mosaic(lon_min: float, lat_min: float, lon_max: float, lat_max: float, z: int,
                 cache: Path) -> tuple[np.ndarray, tuple[float, float, float, float]]:
    """Return (RGB image, (lon_min, lon_max, lat_min, lat_max) extent of the image)."""
    import matplotlib.image as mpimg

    x0, y1 = lonlat_to_tile(lon_min, lat_min, z)
    x1, y0 = lonlat_to_tile(lon_max, lat_max, z)
    tx = range(math.floor(x0), math.floor(x1) + 1)
    ty = range(math.floor(y0), math.floor(y1) + 1)
    if len(tx) * len(ty) > 64:
        raise ValueError("too many tiles; lower the zoom level")
    rows = []
    for y in ty:
        row = []
        for x in tx:
            f = cache / str(z) / str(x) / f"{y}.png"
            if not f.exists():
                f.parent.mkdir(parents=True, exist_ok=True)
                req = urllib.request.Request(GSI_URL.format(z=z, x=x, y=y),
                                             headers={"User-Agent": "windhazard-preview"})
                with urllib.request.urlopen(req, timeout=30) as r:
                    f.write_bytes(r.read())
            img = mpimg.imread(io.BytesIO(f.read_bytes()), format="png")[..., :3]
            row.append(img)
        rows.append(np.concatenate(row, axis=1))
    mosaic = np.concatenate(rows, axis=0)
    lon_a, lat_a = tile_to_lonlat(tx[0], ty[0], z)
    lon_b, lat_b = tile_to_lonlat(tx[-1] + 1, ty[-1] + 1, z)
    return mosaic, (lon_a, lon_b, lat_b, lat_a)
