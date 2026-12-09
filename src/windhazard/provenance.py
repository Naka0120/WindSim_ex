"""Reproducibility metadata (code / config / environment versions)."""

from __future__ import annotations

import datetime as dt
import platform
import subprocess
import sys
from importlib import metadata
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
_PKGS = ("numpy", "scipy", "matplotlib", "trimesh", "shapely", "pyproj", "rasterio", "pydantic", "PyYAML")


def git_info() -> dict[str, object]:
    def g(*args: str) -> str:
        try:
            return subprocess.run(["git", "-C", str(REPO_ROOT), *args], capture_output=True,
                                  text=True, check=True).stdout.strip()
        except (subprocess.CalledProcessError, FileNotFoundError):
            return ""

    return {"commit": g("rev-parse", "HEAD") or None, "dirty": bool(g("status", "--porcelain"))}


def environment() -> dict[str, object]:
    pk = {}
    for p in _PKGS:
        try:
            pk[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            pk[p] = None
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": pk,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
    }
