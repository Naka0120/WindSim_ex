"""Execute OpenFOAM commands locally or inside a Multipass VM.

Each command's stdout/stderr is streamed to ``<case>/logs/log.<name>`` on the
host. A command is considered failed if its exit status is non-zero *or* its
log contains "FOAM FATAL" — exit status alone is not trusted.
"""

from __future__ import annotations

import hashlib
import logging
import re
import shlex
import subprocess
import tarfile
import tempfile
import threading
from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from .case_builder import FoamInstall

log = logging.getLogger(__name__)

BASHRC_CANDIDATES = (
    "/opt/openfoam*/etc/bashrc",
    "/usr/lib/openfoam/openfoam*/etc/bashrc",
    "$HOME/OpenFOAM/OpenFOAM-*/etc/bashrc",
)
FATAL_MARKERS = ("FOAM FATAL ERROR", "FOAM FATAL IO ERROR", "FOAM aborting")


class FoamRunError(RuntimeError):
    pass


@dataclass
class CommandResult:
    name: str
    command: str
    returncode: int
    log_path: Path
    diverged: str | None = None     # reason, if the divergence watchdog stopped the command
    stopped: str | None = None      # reason, if the storage guard stopped it (disk space)
    storage: dict[str, object] | None = None   # storage guard summary (kept / purged writes)
    watch: dict[str, object] | None = None     # what the max-|U| watchdog actually checked

    @property
    def fatal(self) -> bool:
        text = self.log_path.read_text(errors="replace") if self.log_path.exists() else ""
        return any(m in text for m in FATAL_MARKERS)

    @property
    def ok(self) -> bool:
        return self.returncode == 0 and not self.fatal and self.diverged is None and self.stopped is None


# continuity error "sum local" of a healthy run is O(1e-3) or smaller; above this the
# solution has blown up (the next step is usually NaN)
DIVERGED_CONTINUITY = 1.0
_NAN_RESIDUAL = re.compile(r"Initial residual = (?:-?nan|-?inf)", re.I)
_SUM_LOCAL = re.compile(r"sum local = ([^,\s]+)")
_TIME = re.compile(r"^Time = (\S+?)s?\s*$")
# Foundation volFieldValue (operation maxMag, log true, writeLocation yes) — see the
# maxSpeed function object in templates/foundation/system/controlDict
_MAX_U = re.compile(r"maxMag\(all\) of U = (\S+) at location \(([^)]*)\)")


def detect_divergence(text: str, max_speed: float | None = None,
                      state: dict[str, object] | None = None, speed_after: int = 0) -> str | None:
    """Reason string if a solver log shows divergence: NaN/Inf residuals, continuity error
    sum local >= DIVERGED_CONTINUITY, or (if ``max_speed`` is given) a domain-wide maximum
    |U| at or above ``max_speed``. The speed check is skipped during the first
    ``speed_after`` iterations of the run (start-up transient). ``state`` carries the
    first/last iteration across chunks."""
    st = state if state is not None else {}
    for line in text.splitlines():
        m = _TIME.match(line)
        if m:
            st["time"] = m.group(1)
            st.setdefault("start", m.group(1))
            continue
        at = f" (iteration {st['time']})" if "time" in st else ""
        if _NAN_RESIDUAL.search(line):
            return "NaN/Inf residual" + at
        m = _SUM_LOCAL.search(line)
        if m:
            try:
                v = float(m.group(1))
            except ValueError:
                return f"non-numeric continuity error '{m.group(1)}'" + at
            if not v < DIVERGED_CONTINUITY:  # also catches nan
                return f"continuity error sum local = {m.group(1)} >= {DIVERGED_CONTINUITY}" + at
        if max_speed is not None and _iterations_run(st) >= speed_after:
            m = _MAX_U.search(line)
            if m:
                try:
                    u = float(m.group(1))
                except ValueError:
                    u = float("nan")
                # before the first "Time =" line: the function object's evaluation of the
                # start (restart) field itself
                it = st.get("time", "initial_field")
                st["speed_checks"] = int(st.get("speed_checks", 0)) + 1  # type: ignore[call-overload]
                st.setdefault("first_speed_check", {"iteration": it, "max_U": u, "location": m.group(2)})
                prev = st.get("max_speed_seen")
                if not isinstance(prev, dict) or not u <= float(prev["max_U"]):
                    st["max_speed_seen"] = {"iteration": it, "max_U": u, "location": m.group(2)}
                if not u < max_speed:  # also catches nan
                    return (f"max |U| = {m.group(1)} m/s >= threshold {max_speed:.1f} m/s "
                            f"at location ({m.group(2)})" + at)
    return None


def _iterations_run(st: dict[str, object]) -> float:
    """Iterations since the first 'Time =' line of this run (0 before the first one)."""
    try:
        return float(st["time"]) - float(st["start"]) + 1
    except (KeyError, ValueError):
        return 0.0


class FoamRunner(ABC):
    bashrc: str | None = None

    @abstractmethod
    def _shell(self, script: str, stdout: object, timeout: float | None) -> int: ...

    @abstractmethod
    def stream(self, script: str, fh: object, timeout: float | None = None) -> int:
        """Run ``script`` with stdout (binary) to ``fh``; stderr is logged, not mixed in."""

    @abstractmethod
    def workdir(self) -> str:
        """Directory holding the cases on the runner side."""

    def shell_capture(self, script: str, timeout: float = 120) -> str:
        with tempfile.TemporaryFile("w+") as tf:
            rc = self._shell(script, tf, timeout)
            tf.seek(0)
            out = tf.read()
        if rc != 0:
            raise FoamRunError(f"command failed ({rc}): {script}\n{out}")
        return out

    def detect(self, bashrc: str = "auto") -> FoamInstall:
        if bashrc == "auto":
            globs = " ".join(BASHRC_CANDIDATES)
            out = self.shell_capture(f'for f in {globs}; do [ -f "$f" ] && echo "$f"; done; true')
            found = sorted(l.strip() for l in out.splitlines() if l.strip())
            if not found:
                raise FoamRunError("no OpenFOAM installation (etc/bashrc) found")
            bashrc = found[-1]
            if len(found) > 1:
                log.warning("multiple OpenFOAM installations found %s; using %s", found, bashrc)
        out = self.shell_capture(
            f'source {shlex.quote(bashrc)} >/dev/null 2>&1; echo "WH|$WM_PROJECT|$WM_PROJECT_VERSION"'
        )
        line = next((l for l in out.splitlines() if l.startswith("WH|")), "")
        _, project, version = (line.split("|") + ["", "", ""])[:3]
        if not version:
            raise FoamRunError(f"could not read WM_PROJECT_VERSION after sourcing {bashrc}")
        flavor = "esi" if version.startswith("v") else "foundation"
        self.bashrc = bashrc
        foam = FoamInstall(flavor=flavor, version=version, bashrc=bashrc)
        foam.validate()
        return foam

    # user library -------------------------------------------------------
    def ensure_library(self, src: Path) -> str:
        """Build the project OpenFOAM library from ``src`` unless the installed
        build matches the source hash. Returns the source hash."""
        digest = source_hash(src)
        build_dir = self._library_build_dir(src)
        marker = f"{build_dir}/BUILD_HASH"
        check = self.shell_capture(f"cat {shlex.quote(marker)} 2>/dev/null; true").strip()
        if check == digest:
            return digest
        log.info("building OpenFOAM library %s (%s)", src.name, digest[:12])
        self._stage_library_source(src, build_dir)
        out = self.shell_capture(
            f"source {shlex.quote(self.bashrc or '')} >/dev/null 2>&1 && cd {shlex.quote(build_dir)} "
            f"&& wmake libso 2>&1 && echo {digest} > BUILD_HASH", timeout=900)
        if "Error" in out or "error:" in out:
            raise FoamRunError(f"library build failed:\n{out[-3000:]}")
        return digest

    @abstractmethod
    def _library_build_dir(self, src: Path) -> str: ...

    @abstractmethod
    def _stage_library_source(self, src: Path, build_dir: str) -> None: ...

    # case transfer -------------------------------------------------------
    @abstractmethod
    def push_case(self, local: Path) -> None: ...

    @abstractmethod
    def pull(self, local: Path, items: list[str]) -> None: ...

    @abstractmethod
    def case_path(self, local: Path) -> str: ...

    def push_files(self, local: Path, rels: list[str]) -> None:
        """Copy single case files (relative paths) to the runner side (no-op when local)."""
        return None

    def run(self, local: Path, name: str, command: str, timeout: float | None = None,
            watch_divergence: str | None = None, max_speed: float | None = None,
            speed_after: int = 0, guard: Callable[[dict[str, object]], str | None] | None = None
            ) -> CommandResult:
        """Run ``command`` in the case. If ``watch_divergence`` is a process pattern
        (e.g. "foamRun"), the log is watched and matching processes are killed as soon as
        the solution diverges, instead of iterating on NaN until max_iterations.
        ``max_speed`` adds the domain-maximum |U| criterion after ``speed_after`` iterations
        (see detect_divergence). ``guard`` (e.g. storage.RunStorageGuard) is called on every
        watchdog tick with the parsed log state and stops the command when it returns a reason."""
        if self.bashrc is None:
            raise FoamRunError("detect() must be called before run()")
        logs = local / "logs"
        logs.mkdir(exist_ok=True)
        log_path = logs / f"log.{name}"
        script = (
            f"source {shlex.quote(self.bashrc)} >/dev/null 2>&1 && "
            f"cd {shlex.quote(self.case_path(local))} && {command}"
        )
        log.info("[%s] %s", name, command)
        with open(log_path, "w") as fh:
            fh.write(f"# windhazard: {command}\n")
            fh.flush()
            stop = threading.Event()
            found: list[str] = []
            stopped: list[str] = []
            watcher = None
            if watch_divergence:
                watcher = threading.Thread(target=self._watch, daemon=True,
                                           args=(log_path, watch_divergence, stop, found, max_speed, speed_after),
                                           kwargs={"guard": guard, "stopped": stopped})
                watcher.start()
            try:
                rc = self._shell(script, fh, timeout)
            finally:
                stop.set()
                if watcher is not None:
                    watcher.join()
        res = CommandResult(name, command, rc, log_path, found[0] if found else None,
                            stopped[0] if stopped else None)
        if guard is not None and hasattr(guard, "finish"):
            # final state from the whole log (the watcher may not have ticked in a short run)
            res.storage = guard.finish(self._final_state(log_path, max_speed, speed_after, res))
        if watch_divergence and res.watch is None:
            self._final_state(log_path, max_speed, speed_after, res)
        if res.stopped:
            log.error("%s stopped by the storage guard (%s); see %s", name, res.stopped, log_path)
        elif res.diverged:
            log.error("%s stopped: solution diverged (%s); see %s", name, res.diverged, log_path)
        elif not res.ok:
            log.error("%s failed (rc=%s, fatal=%s); see %s", name, rc, res.fatal, log_path)
        return res


    def _watch(self, log_path: Path, pattern: str, stop: threading.Event, found: list[str],
               max_speed: float | None = None, speed_after: int = 0, interval: float = 10.0,
               guard: Callable[[dict[str, object]], str | None] | None = None,
               stopped: list[str] | None = None) -> None:
        pos = 0
        carry = ""
        state: dict[str, object] = {}
        while not stop.wait(interval):
            try:
                with open(log_path, errors="replace") as f:
                    f.seek(pos)
                    chunk = f.read()
                    pos = f.tell()
            except OSError:
                continue
            text = carry + chunk
            # only complete lines are parsed; an incomplete last line is kept for the next read
            complete, _, carry = text.rpartition("\n")
            reason = detect_divergence(complete, max_speed, state, speed_after)
            if reason:
                found.append(reason)
                self.kill(pattern)
                return
            if guard is not None:
                why = guard(state)
                if why:
                    if stopped is not None:
                        stopped.append(why + (f" (iteration {state['time']})" if "time" in state else ""))
                    self.kill(pattern)
                    return

    @staticmethod
    def _final_state(log_path: Path, max_speed: float | None, speed_after: int,
                     res: CommandResult) -> dict[str, object]:
        """Parse the whole log once after the command (start iteration, what the max-|U|
        check saw); stored in res.watch."""
        st: dict[str, object] = {}
        try:
            detect_divergence(log_path.read_text(errors="replace"), max_speed, st, speed_after)
        except OSError:
            pass
        res.watch = {"start_iteration": st.get("start"), "last_iteration": st.get("time"),
                     "speed_check_active": max_speed is not None, "speed_check_after_iterations": speed_after,
                     "threshold_m_s": max_speed, "n_speed_checks": st.get("speed_checks", 0),
                     "first_speed_check": st.get("first_speed_check"), "max_speed_seen": st.get("max_speed_seen")}
        return st

    def kill(self, pattern: str) -> None:
        """Terminate processes whose command line matches ``pattern`` (and mpirun)."""
        q = shlex.quote(pattern)
        self._shell(f"pkill -f {q}; pkill -f 'mpirun.*'{q}; true", subprocess.DEVNULL, 60)


def source_hash(src: Path) -> str:
    """SHA-256 over the library sources (build products excluded)."""
    h = hashlib.sha256()
    for p in sorted(src.rglob("*")):
        rel = p.relative_to(src)
        if p.is_file() and "lnInclude" not in rel.parts and not (
                rel.parts[0] == "Make" and len(rel.parts) > 2):
            h.update(str(rel).encode())
            h.update(p.read_bytes())
    return h.hexdigest()


class LocalRunner(FoamRunner):
    def _shell(self, script: str, stdout: object, timeout: float | None) -> int:
        p = subprocess.run(["bash", "-c", script], stdout=stdout, stderr=subprocess.STDOUT, timeout=timeout)
        return p.returncode

    def stream(self, script: str, fh: object, timeout: float | None = None) -> int:
        p = subprocess.run(["bash", "-c", "set -o pipefail; " + script], stdout=fh, stderr=subprocess.PIPE,
                           timeout=timeout)
        if p.stderr:
            log.warning("%s", p.stderr.decode(errors="replace")[-2000:])
        return p.returncode

    def workdir(self) -> str:
        from ..provenance import REPO_ROOT

        return str(REPO_ROOT / "cases")

    def _library_build_dir(self, src: Path) -> str:
        return str(src.resolve())

    def _stage_library_source(self, src: Path, build_dir: str) -> None:
        return None

    def push_case(self, local: Path) -> None:
        return None

    def pull(self, local: Path, items: list[str]) -> None:
        return None

    def case_path(self, local: Path) -> str:
        return str(local.resolve())


class MultipassRunner(FoamRunner):
    """Runs inside a Multipass VM. The case is copied to a VM-local directory
    (faster and safer than running on an sshfs mount) and selected results are
    copied back as a tar archive."""

    def __init__(self, instance: str, remote_workdir: str) -> None:
        self.instance = instance
        self.remote_workdir = remote_workdir.rstrip("/")

    def _mp(self, args: list[str], stdout: object = None, timeout: float | None = None) -> int:
        p = subprocess.run(["multipass", *args], stdout=stdout or subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=timeout)
        if p.returncode != 0 and stdout is None:
            raise FoamRunError(f"multipass {' '.join(args)} failed: {p.stdout.decode(errors='replace')}")
        return p.returncode

    def _shell(self, script: str, stdout: object, timeout: float | None) -> int:
        return self._mp(["exec", self.instance, "--", "bash", "-c", script], stdout=stdout, timeout=timeout)

    def stream(self, script: str, fh: object, timeout: float | None = None) -> int:
        p = subprocess.run(["multipass", "exec", self.instance, "--", "bash", "-c", "set -o pipefail; " + script],
                           stdout=fh, stderr=subprocess.PIPE, timeout=timeout)
        if p.stderr:
            log.warning("%s", p.stderr.decode(errors="replace")[-2000:])
        return p.returncode

    def workdir(self) -> str:
        return self.remote_workdir

    def case_path(self, local: Path) -> str:
        return f"{self.remote_workdir}/{local.name}"

    def _library_build_dir(self, src: Path) -> str:
        return f"{self.remote_workdir}/_src/{src.name}"

    def _stage_library_source(self, src: Path, build_dir: str) -> None:
        with tempfile.TemporaryDirectory() as td:
            tgz = Path(td) / "src.tgz"
            with tarfile.open(tgz, "w:gz") as tar:
                for p in src.iterdir():
                    if p.name != "lnInclude":
                        tar.add(p, arcname=p.name, filter=lambda ti: None if "/linux" in ti.name else ti)
            self.shell_capture(f"rm -rf {shlex.quote(build_dir)} && mkdir -p {shlex.quote(build_dir)}")
            self._mp(["transfer", str(tgz), f"{self.instance}:{build_dir}/src.tgz"], timeout=300)
        self.shell_capture(f"cd {shlex.quote(build_dir)} && tar xzf src.tgz && rm src.tgz")

    def push_case(self, local: Path) -> None:
        remote = self.case_path(local)
        with tempfile.TemporaryDirectory() as td:
            tgz = Path(td) / f"{local.name}.tgz"
            with tarfile.open(tgz, "w:gz") as tar:
                for p in local.iterdir():
                    if p.name not in ("logs", "results"):
                        tar.add(p, arcname=p.name)
            self.shell_capture(f"rm -rf {shlex.quote(remote)} && mkdir -p {shlex.quote(remote)}")
            self._mp(["transfer", str(tgz), f"{self.instance}:{remote}/case.tgz"], timeout=600)
        self.shell_capture(f"cd {shlex.quote(remote)} && tar xzf case.tgz && rm case.tgz")

    def push_files(self, local: Path, rels: list[str]) -> None:
        remote = self.case_path(local)
        for rel in rels:
            self._mp(["transfer", str(local / rel), f"{self.instance}:{remote}/{rel}"], timeout=300)

    def pull(self, local: Path, items: list[str]) -> None:
        remote = self.case_path(local)
        quoted = " ".join(shlex.quote(i) for i in items)
        self.shell_capture(
            f"cd {shlex.quote(remote)} && tar czf /tmp/wh_pull.tgz --ignore-failed-read {quoted} 2>/dev/null; "
            "test -f /tmp/wh_pull.tgz", timeout=600,
        )
        with tempfile.TemporaryDirectory() as td:
            tgz = Path(td) / "pull.tgz"
            self._mp(["transfer", f"{self.instance}:/tmp/wh_pull.tgz", str(tgz)], timeout=900)
            with tarfile.open(tgz) as tar:
                tar.extractall(local, filter="data")
        self.shell_capture("rm -f /tmp/wh_pull.tgz")


def make_runner(kind: str, instance: str, remote_workdir: str) -> FoamRunner:
    if kind == "multipass":
        return MultipassRunner(instance, remote_workdir)
    if kind == "local":
        return LocalRunner()
    raise ValueError(f"unknown runner {kind}")
