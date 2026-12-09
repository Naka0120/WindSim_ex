"""Disk use of runs (estimate, monitoring, kept iterations) and archiving cases to the host.

- :func:`estimate_run_disk`: bytes a solve will need on the VM and on the host, from the cell
  count (sizes per cell measured on USJ, 2.59 M cells, Foundation 13 binary, 2026-12-02).
- :class:`RunStorageGuard`: called by the solver watchdog. Keeps ``storage.keep_iterations``
  (with keep iterations the solver's purgeWrite is off and the guard removes only writes that
  are neither among the latest ``keep_latest`` nor kept) and stops the run when free disk on the
  VM or the host falls below the configured minimum.
- :func:`archive_cases`: manifest (SHA-256 of every file, symlink targets, directories) on the
  VM -> tar stream (zstd/gzip) to the host -> the archive is read back on the host and every
  entry compared with the manifest. Nothing is deleted here; :func:`delete_archived` deletes
  only after a successful verification and is called only on an explicit user request.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
import math
import re
import shlex
import shutil
import subprocess
import tarfile
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO

log = logging.getLogger(__name__)

GB = 1024 ** 3
# measured (USJ_270deg_80994664, Foundation 13, binary, 4 processors, 2026-12-02)
BYTES_PER_CELL_WRITE = {"binary": 85.0, "ascii": 210.0}   # U p k epsilon nut phi (+ uniform)
BYTES_PER_CELL_MESH = 140.0                                # polyMesh (decomposed or not)
BYTES_PER_PLANE_POINT = 110.0                              # raw cutPlane sample, U and k
PLANE_POINTS_PER_CELL_AREA = 4.5                           # cutPlane points per ground cell
BYTES_PER_PROBE_VALUE = 17.0                               # ascii probe output, per scalar per iteration
BYTES_PER_LOG_ITERATION = 1100.0
# memory, measured on USJ (Foundation 13): snappyHexMesh (serial) used about 4.3 GB at its peak of
# 3.28 M cells (before removing the cells inside buildings, 2026-12-01); the 4-process solver used at
# most 5.05 GB (used + swap, incl. the OS) at 2.59 M cells (2026-12-04). Rounded up.
BYTES_MEM_PER_CELL_SNAPPY = 1400.0       # per peak cell (cells_before_removal)
BYTES_MEM_PER_CELL_SOLVER = 2000.0       # per final cell, incl. OS and MPI overhead at 4 processes


class StorageError(RuntimeError):
    pass


def count_snapshots(first: int, last: int, interval: int | None, start: int | None = None) -> int:
    """Evaluation-plane snapshots written by a run from iteration ``first`` (its start time) to
    ``last``: every multiple of ``interval`` in (first, last] that is >= ``start``, plus the start
    time itself when no start is set (sampled at the start, as OpenFOAM does)."""
    if not interval:
        return 0
    lo = first + 1 if start is None else max(first + 1, start)
    n = max(0, last // interval - (lo - 1) // interval) if last >= lo else 0
    return n + (1 if start is None else 0)


def estimate_run_disk(*, n_cells: int, n_procs: int, write_format: str, n_iterations: int,
                      write_interval: int, keep_latest: int, n_keep: int,
                      plane_snapshot_interval: int | None, plane_points: int,
                      plane_snapshot_start: int | None = None, start_iteration: int = 0,
                      n_probe_points: int, n_probe_scalars: int, retrieve_fields: bool) -> dict[str, float]:
    """Upper estimate [bytes] of what one solve adds on the VM and on the host."""
    w = n_cells * BYTES_PER_CELL_WRITE[write_format]
    mesh = n_cells * BYTES_PER_CELL_MESH
    n_writes_total = n_iterations // write_interval
    # latest writes + the one being written + kept iterations (+ decomposed initial fields)
    n_writes_vm = min(n_writes_total, keep_latest + 1 + n_keep) + (1 if n_procs > 1 else 0)
    vm = n_writes_vm * w
    if n_procs > 1:
        vm += mesh + w              # decomposed mesh, reconstructed latest time
    n_snap = count_snapshots(start_iteration, start_iteration + n_iterations, plane_snapshot_interval,
                             plane_snapshot_start)
    snaps = n_snap * plane_points * BYTES_PER_PLANE_POINT
    probes = n_iterations * n_probe_points * n_probe_scalars * BYTES_PER_PROBE_VALUE
    logs = n_iterations * BYTES_PER_LOG_ITERATION
    vm += snaps + probes + logs
    host = snaps + probes + logs + ((mesh + w) if retrieve_fields else 0.0)
    return {"vm_bytes": vm, "host_bytes": host, "bytes_per_write": w, "n_writes_on_vm": n_writes_vm,
            "plane_snapshots": n_snap, "basis": "per-cell sizes measured on USJ 2026-12-02 (Foundation 13)"}


def estimate_mesh_resources(*, cells: int, cells_peak: int) -> dict[str, float]:
    """Upper estimates before meshing from the (upper) cell estimates: snappyHexMesh and solver
    memory, and the mesh on disk (written once, at the final cell count)."""
    return {"snappy_memory_bytes": cells_peak * BYTES_MEM_PER_CELL_SNAPPY,
            "solver_memory_bytes": cells * BYTES_MEM_PER_CELL_SOLVER,
            "mesh_disk_bytes": cells * BYTES_PER_CELL_MESH,
            "basis": "per-cell memory/disk measured on USJ 2026-12-01..04 (Foundation 13)"}


def remote_memory_bytes(runner: object) -> dict[str, int]:
    out = runner.shell_capture("free -b")  # type: ignore[attr-defined]
    mem = next(l.split() for l in out.splitlines() if l.startswith("Mem:"))
    swp = next((l.split() for l in out.splitlines() if l.startswith("Swap:")), ["Swap:", "0", "0", "0"])
    return {"mem_total": int(mem[1]), "mem_available": int(mem[6]), "swap_total": int(swp[1]),
            "swap_free": int(swp[3])}


def check_mesh_resources(est: dict[str, float], mem: dict[str, int], vm_free: int,
                         min_vm_gb: float) -> tuple[list[str], list[str]]:
    """(reasons not to start, warnings). Memory: refuse if a step needs more than the VM's RAM +
    swap; warn if it needs more than the available RAM (swap will be used: slow)."""
    stop, warn = [], []
    limit = mem["mem_available"] + mem["swap_free"]
    for key, name in (("snappy_memory_bytes", "snappyHexMesh"), ("solver_memory_bytes", "solver")):
        need = est[key]
        if need > limit:
            stop.append(f"{name}: estimated memory {need / GB:.2f} GB > available RAM + free swap {limit / GB:.2f} GB")
        elif need > mem["mem_available"]:
            warn.append(f"{name}: estimated memory {need / GB:.2f} GB > available RAM {mem['mem_available'] / GB:.2f} GB "
                        "(swap will be used)")
    if vm_free - est["mesh_disk_bytes"] < min_vm_gb * GB:
        stop.append(f"VM: free {vm_free / GB:.2f} GB - mesh {est['mesh_disk_bytes'] / GB:.2f} GB < minimum {min_vm_gb:g} GB")
    return stop, warn


def remote_free_bytes(runner: object, path: str) -> int:
    out = runner.shell_capture(f"df -B1 --output=avail {shlex.quote(path)} | tail -1")  # type: ignore[attr-defined]
    return int(out.strip().splitlines()[-1])


def host_free_bytes(path: Path) -> int:
    p = path
    while not p.exists():
        p = p.parent
    return shutil.disk_usage(p).free


def check_free_space(required: dict[str, float], vm_free: int, host_free: int,
                     min_vm_gb: float, min_host_gb: float) -> list[str]:
    """Reasons why the run must not start (empty list = enough space)."""
    out = []
    if vm_free - required["vm_bytes"] < min_vm_gb * GB:
        out.append(f"VM: free {vm_free / GB:.2f} GB - needed {required['vm_bytes'] / GB:.2f} GB "
                   f"< minimum {min_vm_gb:g} GB")
    if host_free - required["host_bytes"] < min_host_gb * GB:
        out.append(f"host: free {host_free / GB:.2f} GB - needed {required['host_bytes'] / GB:.2f} GB "
                   f"< minimum {min_host_gb:g} GB")
    return out


def times_to_purge(written: list[float], start: float, keep_latest: int, keep: set[float]) -> list[float]:
    """Field writes to delete: written during this run (> start), older than the latest
    ``keep_latest`` writes, and not in ``keep``."""
    run = sorted(t for t in written if t > start)
    latest = set(run[-keep_latest:]) if keep_latest > 0 else set()
    return [t for t in run if t not in latest and t not in keep]


@dataclass
class RunStorageGuard:
    """Hook for the solver watchdog (FoamRunner.run(guard=...))."""
    runner: object
    remote_case: str
    host_path: Path
    n_procs: int
    keep_latest: int
    keep_iterations: list[int]
    purge_by_guard: bool              # True when the solver's purgeWrite is off (keep iterations)
    min_free_vm_gb: float
    min_free_host_gb: float
    check_interval_s: float = 60.0
    min_free_memory_mb: float | None = None   # stop when available memory + free swap falls below
    resource_log: Path | None = None          # CSV: time, iteration, memory, swap, disk (VM, host)
    events: list[dict[str, object]] = field(default_factory=list)
    _last_check: float = 0.0
    _start: float | None = None
    _mem: dict[str, float] = field(default_factory=dict)

    def _memory(self, it: object) -> str | None:
        """Sample VM memory every call (watchdog tick); record extremes; stop reason if exhausted."""
        out = self.runner.shell_capture("free -m")  # type: ignore[attr-defined]
        mem = next((l.split() for l in out.splitlines() if l.startswith("Mem:")), None)
        swp = next((l.split() for l in out.splitlines() if l.startswith("Swap:")), None)
        if not mem:
            return None
        avail, used = float(mem[6]), float(mem[2])
        sw_used, sw_free = (float(swp[2]), float(swp[3])) if swp else (0.0, 0.0)
        m = self._mem
        m["samples"] = m.get("samples", 0) + 1
        m["min_available_mb"] = min(m.get("min_available_mb", avail), avail)
        m["max_used_mb"] = max(m.get("max_used_mb", used), used)
        m["max_swap_used_mb"] = max(m.get("max_swap_used_mb", sw_used), sw_used)
        m["min_available_plus_swap_free_mb"] = min(m.get("min_available_plus_swap_free_mb", avail + sw_free),
                                                   avail + sw_free)
        if self.resource_log is not None:
            new = not self.resource_log.exists()
            self.resource_log.parent.mkdir(parents=True, exist_ok=True)
            with open(self.resource_log, "a") as fh:
                if new:
                    fh.write("time,iteration,mem_used_mb,mem_available_mb,swap_used_mb,swap_free_mb\n")
                fh.write(f"{time.strftime('%H:%M:%S')},{it},{used:g},{avail:g},{sw_used:g},{sw_free:g}\n")
        if self.min_free_memory_mb is not None and avail + sw_free < self.min_free_memory_mb:
            return (f"VM memory: available {avail:g} MB + free swap {sw_free:g} MB < "
                    f"storage.min_free_memory_mb {self.min_free_memory_mb:g} MB")
        return None

    def _time_dirs(self) -> list[float]:
        base = f"{self.remote_case}/processor0" if self.n_procs > 1 else self.remote_case
        out = self.runner.shell_capture(f"ls -1 {shlex.quote(base)} 2>/dev/null; true")  # type: ignore[attr-defined]
        ts = []
        for name in out.split():
            try:
                ts.append(float(name))
            except ValueError:
                pass
        return ts

    def purge(self) -> None:
        if not self.purge_by_guard:
            return
        ts = self._time_dirs()
        if self._start is None:
            return
        doomed = times_to_purge(ts, self._start, self.keep_latest, {float(k) for k in self.keep_iterations})
        if not doomed:
            return
        names = " ".join(shlex.quote(f"{t:g}") for t in doomed)
        if self.n_procs > 1:
            cmd = f"cd {shlex.quote(self.remote_case)} && for p in processor*; do (cd $p && rm -rf {names}); done"
        else:
            cmd = f"cd {shlex.quote(self.remote_case)} && rm -rf {names}"
        self.runner.shell_capture(cmd)  # type: ignore[attr-defined]
        self.events.append({"purged": [float(t) for t in doomed]})

    def __call__(self, state: dict[str, object]) -> str | None:
        if self._start is None and "start" in state:
            self._start = float(state["start"]) - 1      # the start time (first iteration - 1)
        try:
            why = self._memory(state.get("time"))
        except Exception as exc:  # a failed sample must not stop the run
            log.warning("memory sample failed: %s", exc)
            why = None
        if why:
            return why
        now = time.monotonic()
        if now - self._last_check < self.check_interval_s:
            return None
        self._last_check = now
        try:
            self.purge()
            vm = remote_free_bytes(self.runner, self.remote_case)
        except Exception as exc:  # do not kill a run because a df/ls call failed once
            log.warning("storage guard check failed: %s", exc)
            return None
        host = host_free_bytes(self.host_path)
        d = self._mem
        d["min_vm_free_gb"] = min(d.get("min_vm_free_gb", vm / GB), vm / GB)
        d["min_host_free_gb"] = min(d.get("min_host_free_gb", host / GB), host / GB)
        if vm < self.min_free_vm_gb * GB:
            return f"VM free disk {vm / GB:.2f} GB < storage.min_free_disk_gb_vm {self.min_free_vm_gb:g} GB"
        if host < self.min_free_host_gb * GB:
            return f"host free disk {host / GB:.2f} GB < storage.min_free_disk_gb_host {self.min_free_host_gb:g} GB"
        return None

    def finish(self, state: dict[str, object] | None = None) -> dict[str, object]:
        """Final purge and a check that every kept iteration that was reached exists.
        ``state`` is the parsed state of the whole solver log (start iteration)."""
        if self._start is None and state and "start" in state:
            self._start = float(state["start"]) - 1  # type: ignore[arg-type]
        try:
            self._memory(state.get("time") if state else None)   # at least one sample per run
        except Exception as exc:
            log.warning("memory sample failed: %s", exc)
        if self._start is not None:
            try:
                self.purge()
            except Exception as exc:
                log.warning("final purge failed: %s", exc)
        ts = set(self._time_dirs())
        missing = [k for k in self.keep_iterations if self._start is not None and k > self._start
                   and float(k) <= max(ts, default=-1) and float(k) not in ts]
        return {"kept": sorted(float(k) for k in self.keep_iterations if float(k) in ts),
                "missing_kept": missing, "events": self.events[-20:],
                "resources": dict(self._mem), "resource_log": str(self.resource_log) if self.resource_log else None}


# ------------------------------------------------------------------ archive / verify
def verify_tar_stream(stream: IO[bytes], files: dict[str, str], links: dict[str, str],
                      dirs: set[str]) -> dict[str, object]:
    """Compare a tar stream with manifests (path -> sha256, path -> symlink target, dirs).
    Hard links are resolved to their target (a file's hash or a symlink's target)."""
    def norm(p: str) -> str:
        p = p[2:] if p.startswith("./") else p
        return p.rstrip("/")

    seen_f: dict[str, str] = {}
    seen_l: dict[str, str] = {}
    seen_d: set[str] = set()
    kind: dict[str, str] = {}
    with tarfile.open(fileobj=stream, mode="r|") as tf:
        for m in tf:
            name = norm(m.name)
            if m.isfile():
                f = tf.extractfile(m)
                h = hashlib.sha256()
                assert f is not None
                for b in iter(lambda: f.read(1 << 20), b""):
                    h.update(b)
                seen_f[name] = h.hexdigest(); kind[name] = "f"
            elif m.issym():
                seen_l[name] = m.linkname; kind[name] = "l"
            elif m.islnk():
                tgt = norm(m.linkname)
                if kind.get(tgt) == "l":
                    seen_l[name] = seen_l[tgt]; kind[name] = "l"
                else:
                    seen_f[name] = seen_f.get(tgt, "MISSING_LINK_TARGET"); kind[name] = "f"
            elif m.isdir():
                seen_d.add(name)
            else:
                kind[name] = "other"

    def cmp(exp: dict[str, str], got: dict[str, str]) -> tuple[list[str], list[str], list[str]]:
        return ([p for p in got if p in exp and exp[p] != got[p]], [p for p in exp if p not in got],
                [p for p in got if p not in exp])

    fb, fm, fe = cmp(files, seen_f)
    lb, lm, le = cmp(links, seen_l)
    dm, de = sorted(dirs - seen_d), sorted(seen_d - dirs)
    other = [p for p, k in kind.items() if k == "other"]
    ok = not (fb or fm or fe or lb or lm or le or dm or de or other)
    return {"files": {"manifest": len(files), "archive": len(seen_f), "mismatched": fb[:20], "missing": fm[:20], "extra": fe[:20]},
            "symlinks": {"manifest": len(links), "archive": len(seen_l), "mismatched": lb[:20], "missing": lm[:20], "extra": le[:20]},
            "dirs": {"manifest": len(dirs), "archive": len(seen_d), "missing": dm[:20], "extra": de[:20]},
            "other_entries": other[:20], "ok": ok}


def parse_manifests(sha: str, links: str, dirs: str) -> tuple[dict[str, str], dict[str, str], set[str]]:
    norm = lambda p: p[2:] if p.startswith("./") else p  # noqa: E731
    f = {}
    for ln in sha.splitlines():
        if ln.strip():
            h, p = ln.split("  ", 1); f[norm(p)] = h
    lk = {}
    for ln in links.splitlines():
        if ln.strip():
            p, t = ln.split(" -> ", 1); lk[norm(p)] = t
    d = {norm(ln) for ln in dirs.splitlines() if ln.strip()}
    return f, lk, d


_SAFE = re.compile(r"^[A-Za-z0-9_.+-]+$")


def archive_cases(runner: object, workdir: str, cases: list[str], name: str, target_dir: Path,
                  compress: str, min_free_host_gb: float) -> dict[str, object]:
    """Archive ``cases`` (directories in ``workdir`` on the runner side) to ``target_dir`` and
    verify it. Deletes nothing. Raises StorageError if the host has too little space."""
    for c in [*cases, name]:
        if not _SAFE.match(c):
            raise StorageError(f"unsafe name {c!r}")
    wd = shlex.quote(workdir)
    q = " ".join(shlex.quote(c) for c in cases)
    size = int(runner.shell_capture(f"cd {wd} && du -sb --total {q} | tail -1 | cut -f1").strip())  # type: ignore[attr-defined]
    free = host_free_bytes(target_dir)
    if free - size < min_free_host_gb * GB:
        raise StorageError(f"host free {free / GB:.2f} GB - archive up to {size / GB:.2f} GB "
                           f"< storage.min_free_disk_gb_host {min_free_host_gb:g} GB")
    target_dir.mkdir(parents=True, exist_ok=True)
    # runner-side clock, taken before the manifest: later changes are refused by delete_archived
    created = runner.shell_capture("date '+%Y-%m-%d %H:%M:%S'").strip()  # type: ignore[attr-defined]
    sha = runner.shell_capture(f"cd {wd} && find {q} -type f | sort | xargs -d '\\n' -r sha256sum", timeout=7200)  # type: ignore[attr-defined]
    lnk = runner.shell_capture(f"cd {wd} && find {q} -type l -printf '%p -> %l\\n' | sort")  # type: ignore[attr-defined]
    drs = runner.shell_capture(f"cd {wd} && find {q} -type d | sort")  # type: ignore[attr-defined]
    for ext, text in (("sha256", sha), ("symlinks", lnk), ("dirs", drs)):
        (target_dir / f"{name}.{ext}").write_text(text)
    if compress == "zstd":
        if not shutil.which("zstd"):
            raise StorageError("zstd not found on the host (needed to verify a zstd archive)")
        runner.shell_capture("command -v zstd")  # type: ignore[attr-defined]
        pack, suffix = "zstd -3 -T0 -q", "tar.zst"
    else:
        pack, suffix = "gzip -c", "tar.gz"
    arc = target_dir / f"{name}.{suffix}"
    t0 = time.time()
    with open(arc, "wb") as fh:
        rc = runner.stream(f"cd {wd} && tar cf - {q} | {pack}", fh)  # type: ignore[attr-defined]
    if rc != 0:
        raise StorageError(f"archive stream failed (rc={rc}); {arc} is incomplete")
    files, links, dirs = parse_manifests(sha, lnk, drs)
    if compress == "zstd":
        p = subprocess.Popen(["zstd", "-dc", "-q", str(arc)], stdout=subprocess.PIPE)
        assert p.stdout is not None
        res = verify_tar_stream(p.stdout, files, links, dirs)
        p.stdout.close()
        if p.wait() != 0:
            res["ok"] = False; res["decompress_error"] = True
    else:
        with gzip.open(arc, "rb") as g:
            res = verify_tar_stream(g, files, links, dirs)
    res.update({"archive": str(arc), "archive_bytes": arc.stat().st_size, "source_bytes": size,
                "cases": cases, "workdir": workdir, "seconds": round(time.time() - t0, 1),
                "created": created})
    (target_dir / f"{name}.verify.json").write_text(json.dumps(res, indent=1))
    return res


def delete_archived(runner: object, verify_json: Path) -> list[str]:
    """Delete the archived cases on the runner side - only if the verification passed and
    nothing changed since the manifest (files newer than the archive are refused)."""
    res = json.loads(verify_json.read_text())
    if not res.get("ok"):
        raise StorageError(f"{verify_json}: verification did not pass; nothing deleted")
    wd = shlex.quote(res["workdir"])
    q = " ".join(shlex.quote(c) for c in res["cases"])
    newer = runner.shell_capture(  # type: ignore[attr-defined]
        f"cd {wd} && find {q} -newermt {shlex.quote(res['created'])} | head -5").strip()
    if newer:
        raise StorageError(f"files changed after archiving ({newer.splitlines()[:5]}); nothing deleted")
    runner.shell_capture(f"cd {wd} && rm -rf {q}")  # type: ignore[attr-defined]
    return list(res["cases"])


def fmt_gb(b: float) -> str:
    return f"{b / GB:.2f} GB" if math.isfinite(b) else "n/a"
