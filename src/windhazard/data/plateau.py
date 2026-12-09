"""PLATEAU CityGML acquisition: fetch only the needed members of the city ZIP.

PLATEAU distributes one ZIP per city and year (Osaka 2022: about 1.4 GB). The building
files are split by JIS X 0410 third-level mesh (``udx/bldg/{mesh}_bldg_6697_*.gml``),
so only the meshes that overlap the data extent are needed. The distribution server
supports HTTP Range requests, so the ZIP central directory and the selected members
are read without downloading the whole archive.

Each fetched file is checked against the CRC-32 stored in the ZIP. A provenance record
(URL, ETag, Last-Modified, member name, sizes, SHA-256, fetch time) is written next to
the files.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import io
import json
import logging
import re
import time
import urllib.error
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)

USER_AGENT = "windhazard-data-fetch/0.1"


class FetchError(RuntimeError):
    pass


class RangeFile(io.RawIOBase):
    """Read-only, seekable view of a remote file via HTTP Range requests."""

    def __init__(self, url: str, timeout: float = 120.0, retries: int = 4) -> None:
        self.url, self.pos, self.fetched = url, 0, 0
        self.timeout, self.retries = timeout, retries
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            self.size = int(r.headers["Content-Length"])
            self.etag = r.headers.get("ETag")
            self.last_modified = r.headers.get("Last-Modified")
            if r.headers.get("Accept-Ranges", "").lower() != "bytes":
                raise FetchError(f"server does not advertise byte ranges: {url}")

    def seekable(self) -> bool:
        return True

    def readable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, off: int, whence: int = 0) -> int:
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off)
        return self.pos

    def readinto(self, b) -> int:  # type: ignore[no-untyped-def]
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        headers = {"Range": f"bytes={self.pos}-{self.pos + n - 1}", "User-Agent": USER_AGENT}
        if self.etag:
            headers["If-Range"] = self.etag  # file changed on the server -> full 200, rejected below
        for attempt in range(self.retries):
            try:
                req = urllib.request.Request(self.url, headers=headers)
                with urllib.request.urlopen(req, timeout=self.timeout) as r:
                    if r.status != 206:
                        raise FetchError(f"expected 206 Partial Content, got {r.status} "
                                         "(remote file may have changed)")
                    data = r.read()
                break
            except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
                if attempt == self.retries - 1:
                    raise FetchError(f"range request failed: {exc}") from exc
                time.sleep(2 ** attempt)
        b[: len(data)] = data
        self.pos += len(data)
        self.fetched += len(data)
        return len(data)


@dataclass
class MemberInfo:
    name: str
    compress_size: int
    file_size: int


def building_members(zf: zipfile.ZipFile, meshes: list[str]) -> dict[str, list[zipfile.ZipInfo]]:
    """Building GML members per mesh code (``udx/bldg/{mesh}_bldg_*.gml``)."""
    out: dict[str, list[zipfile.ZipInfo]] = {m: [] for m in meshes}
    pat = re.compile(r"(^|/)udx/bldg/(\d+)_bldg_[^/]*\.gml$")
    for info in zf.infolist():
        m = pat.search(info.filename)
        if m and m.group(2) in out:
            out[m.group(2)].append(info)
    return out


def fetch_buildings(url: str, meshes: list[str], dest: Path, dry_run: bool = False) -> dict[str, object]:
    """Fetch the building GML files for ``meshes`` from the PLATEAU city ZIP at ``url``.

    Files already present with a matching SHA-256 in the provenance record are skipped.
    Meshes with no building file are reported (they may simply contain no buildings,
    e.g. sea), not treated as an error.
    """
    rf = RangeFile(url)
    zf = zipfile.ZipFile(io.BufferedReader(rf, buffer_size=1 << 20))
    members = building_members(zf, meshes)
    dest.mkdir(parents=True, exist_ok=True)
    prov_path = dest / "provenance.json"
    old = json.loads(prov_path.read_text()) if prov_path.is_file() else {}
    old_files = {f["member"]: f for f in old.get("files", [])} if old.get("etag") == rf.etag else {}

    files = []
    for mesh, infos in members.items():
        for info in infos:
            local = dest / Path(info.filename).name
            rec = {"mesh": mesh, "member": info.filename, "local": local.name,
                   "compressed_bytes": info.compress_size, "bytes": info.file_size,
                   "crc32": f"{info.CRC:08x}"}
            prev = old_files.get(info.filename)
            if prev and local.is_file() and _sha256(local) == prev.get("sha256"):
                rec.update(sha256=prev["sha256"], fetched_utc=prev["fetched_utc"])
                files.append(rec)
                log.info("up to date: %s", local.name)
                continue
            if dry_run:
                files.append(rec)
                continue
            log.info("fetching %s (%.2f MB compressed)", info.filename, info.compress_size / 1e6)
            data = zf.read(info)  # zipfile verifies CRC-32 and raises BadZipFile on mismatch
            tmp = local.with_suffix(local.suffix + ".part")
            tmp.write_bytes(data)
            tmp.replace(local)
            rec.update(sha256=hashlib.sha256(data).hexdigest(),
                       fetched_utc=dt.datetime.now(dt.UTC).isoformat(timespec="seconds"))
            files.append(rec)

    result: dict[str, object] = {
        "source_url": url, "archive_bytes": rf.size, "etag": rf.etag, "last_modified": rf.last_modified,
        "meshes_requested": meshes,
        "meshes_without_buildings": [m for m, v in members.items() if not v],
        "files": files, "transferred_bytes": rf.fetched, "dry_run": dry_run,
    }
    if not dry_run:
        prov_path.write_text(json.dumps(result, indent=2, ensure_ascii=False))
    return result


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
