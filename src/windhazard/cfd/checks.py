"""Parsers and acceptance checks for meshing and solver output (requirements §5.2-5.3)."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .abl import ABLProfile

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


# --------------------------------------------------------------------------- checkMesh
@dataclass
class MeshCheck:
    ok: bool
    n_cells: int | None
    max_non_orthogonality: float | None
    max_skewness: float | None
    failed_checks: int
    flagged_lines: list[str] = field(default_factory=list)


def parse_checkmesh(text: str) -> MeshCheck:
    cells = re.search(r"^\s*cells:\s+(\d+)", text, re.M)
    nonortho = re.search(rf"Mesh non-orthogonality Max:\s*({_NUM})", text)
    skew = re.search(rf"Max skewness\s*=\s*({_NUM})", text)
    failed = re.search(r"Failed\s+(\d+)\s+mesh checks", text)
    flagged = [l.strip() for l in text.splitlines() if l.strip().startswith("***")]
    ok = "Mesh OK." in text and failed is None
    return MeshCheck(
        ok=ok,
        n_cells=int(cells.group(1)) if cells else None,
        max_non_orthogonality=float(nonortho.group(1)) if nonortho else None,
        max_skewness=float(skew.group(1)) if skew else None,
        failed_checks=int(failed.group(1)) if failed else 0,
        flagged_lines=flagged,
    )


# --------------------------------------------------------------------------- solver log
@dataclass
class SolverLog:
    iterations: list[float]
    residuals: dict[str, list[float]]           # first initial residual per iteration
    continuity_local: list[float]
    solver_converged: bool
    completed: bool                              # reached "End"
    fatal: bool

    def last(self, name: str) -> float | None:
        r = self.residuals.get(name)
        return r[-1] if r else None


_TIME = re.compile(rf"^Time = ({_NUM})s?\s*$")
_SOLVE = re.compile(rf"Solving for (\w+), Initial residual = ({_NUM})")
_CONT = re.compile(rf"time step continuity errors : sum local = ({_NUM})")


def parse_solver_log(text: str) -> SolverLog:
    iters: list[float] = []
    res: dict[str, list[float]] = {}
    cont: list[float] = []
    seen: set[str] = set()
    for line in text.splitlines():
        m = _TIME.match(line.strip())
        if m:
            iters.append(float(m.group(1)))
            seen = set()
            continue
        if not iters:
            continue
        m = _SOLVE.search(line)
        if m:
            name, val = m.group(1), float(m.group(2))
            if name not in seen:  # keep the first solve of each field per iteration
                res.setdefault(name, []).append(val)
                seen.add(name)
            continue
        m = _CONT.search(line)
        if m:
            cont.append(float(m.group(1)))
    # combine velocity components into U = max component residual
    comps = [res[c] for c in ("Ux", "Uy", "Uz") if c in res]
    if comps:
        n = min(len(c) for c in comps)
        res["U"] = [max(c[i] for c in comps) for i in range(n)]
    return SolverLog(
        iterations=iters, residuals=res, continuity_local=cont,
        solver_converged=bool(re.search(r"converged in \d+ iterations", text)),
        completed=bool(re.search(r"^End\s*$", text, re.M)),
        fatal="FOAM FATAL" in text,
    )


# --------------------------------------------------------------------------- probes
def parse_probes(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read a vector probes file -> (times[n], values[n, n_probes, 3])."""
    times, rows = [], []
    vec = re.compile(rf"\(\s*({_NUM})\s+({_NUM})\s+({_NUM})\s*\)")
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        t = float(line.split()[0])
        vs = [[float(a), float(b), float(c)] for a, b, c in vec.findall(line)]
        times.append(t)
        rows.append(vs)
    if not rows:
        raise ValueError(f"no probe data in {path}")
    return np.asarray(times), np.asarray(rows)


def parse_scalar_probes(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read a scalar probes file -> (times[n], values[n, n_probes])."""
    data = [list(map(float, l.split())) for l in path.read_text().splitlines()
            if l.strip() and not l.lstrip().startswith("#")]
    if not data:
        raise ValueError(f"no probe data in {path}")
    arr = np.asarray(data)
    return arr[:, 0], arr[:, 1:]


def _rel_variation(series: np.ndarray, window: int) -> float:
    w = series[-window:]
    mean = np.abs(w.mean(axis=0))
    return float(np.max((w.max(axis=0) - w.min(axis=0)) / np.where(mean > 1e-30, mean, 1e-30)))


def find_probe_file(case: Path, field_name: str = "U") -> Path | None:
    cands = find_probe_files(case, field_name)
    return cands[-1] if cands else None


def find_probe_files(case: Path, field_name: str = "U", function: str = "probes") -> list[Path]:
    """Probe files of all restarts (one directory per start time), oldest first."""
    return sorted((case / "postProcessing" / function).glob(f"*/{field_name}"),
                  key=lambda p: float(p.parent.name))


def load_probes(case: Path, field_name: str, vector: bool,
                function: str = "probes") -> tuple[np.ndarray, np.ndarray] | None:
    """Concatenate probe series across restarts; later files win for repeated times."""
    files = find_probe_files(case, field_name, function)
    if not files:
        return None
    ts, vs = [], []
    for f in files:
        t, v = parse_probes(f) if vector else parse_scalar_probes(f)
        if ts:  # drop samples of the earlier file that the restart repeats
            older = ts[-1] < t[0]
            ts[-1], vs[-1] = ts[-1][older], vs[-1][older]
        ts.append(t)
        vs.append(v)
    return np.concatenate(ts), np.concatenate(vs)


@dataclass
class AveragingReport:
    stationary: bool
    window_first: float
    window_last: float
    rel_diff_halves: list[float]          # per monitor: |mean(1st half) - mean(2nd half)| / mean
    max_residual_in_window: dict[str, float]
    reasons: list[str]


def assess_averaging(log: SolverLog, times: np.ndarray, monitor_speed: np.ndarray, t_start: float,
                     tol: float, max_cont: float) -> AveragingReport:
    """Acceptance for iteration-averaged results: the running mean must be
    statistically stationary (both halves of the averaging window agree) and the
    solution must stay bounded (no divergence, continuity error small)."""
    reasons: list[str] = []
    sel = times > t_start
    w = monitor_speed[sel]
    if len(w) < 20:
        return AveragingReport(False, float("nan"), float("nan"), [], {},
                               [f"only {len(w)} probe samples in the averaging window"])
    h = len(w) // 2
    m1, m2 = w[:h].mean(axis=0), w[h:].mean(axis=0)
    rel = list((np.abs(m1 - m2) / np.maximum(np.abs(w.mean(axis=0)), 1e-6)).astype(float))
    if max(rel) > tol:
        reasons.append(f"monitor mean differs by {max(rel):.2%} between window halves (> {tol:.0%})")
    it = np.asarray(log.iterations)
    in_win = it > t_start
    max_res = {}
    for k, r in log.residuals.items():
        r = np.asarray(r)
        if len(r) == len(it) and in_win.any():
            max_res[k] = float(r[in_win].max())
    if max_res.get("p", 0.0) >= 1.0:
        reasons.append("pressure residual reached 1 in the averaging window (diverging)")
    cont = log.continuity_local[-1] if log.continuity_local else None
    if cont is None or cont > max_cont:
        reasons.append(f"continuity error {cont} > {max_cont}")
    if log.fatal:
        reasons.append("FOAM FATAL in solver log")
    return AveragingReport(not reasons, float(times[sel][0]), float(times[sel][-1]), rel, max_res, reasons)


# --------------------------------------------------------------------------- acceptance
@dataclass
class ConvergenceReport:
    converged: bool
    residuals_ok: bool
    probes_ok: bool | None
    continuity_ok: bool
    final_residuals: dict[str, float | None]
    probe_variation: list[float]
    n_iterations: int
    reasons: list[str]
    residual_status: dict[str, str] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)


def assess_convergence(log: SolverLog, thresholds: dict[str, float], probe_speed: np.ndarray | None,
                       window: int, rel_tol: float, max_cont: float,
                       plateau_fields: list[str] | None = None, plateau_tol: float = 1e-3,
                       field_probes: dict[str, np.ndarray] | None = None) -> ConvergenceReport:
    """Acceptance test. A residual above its threshold is accepted only for a
    field in ``plateau_fields`` whose residual is flat over ``window`` and whose
    own probe values vary by at most ``rel_tol`` over the same window."""
    reasons: list[str] = []
    notes: list[str] = []
    status: dict[str, str] = {}
    finals = {k: log.last(k) for k in thresholds}
    residuals_ok = True
    plateau_fields = plateau_fields or []
    field_probes = field_probes or {}
    for k, thr in thresholds.items():
        v = finals[k]
        if v is None:
            residuals_ok = False
            status[k] = "missing"
            reasons.append(f"no residual found for {k}")
            continue
        if v <= thr:
            status[k] = "below_threshold"
            continue
        hist = np.asarray(log.residuals.get(k, []))
        if k in plateau_fields and len(hist) >= window:
            flat = _rel_variation(hist, window)
            probe = field_probes.get(k)
            pvar = _rel_variation(probe, window) if probe is not None and len(probe) >= window else None
            if flat <= plateau_tol and pvar is not None and pvar <= rel_tol:
                status[k] = "plateau_stationary"
                notes.append(f"{k} residual stalled at {v:.2e} (> {thr:.1e}) but is flat "
                             f"({flat:.1e}) and {k} probes vary by {pvar:.2%} over {window} iterations")
                continue
            reasons.append(f"{k} residual {v:.2e} > {thr:.1e} (flatness {flat:.1e}, probe variation {pvar})")
        else:
            reasons.append(f"{k} initial residual {v:.2e} > {thr:.1e}")
        status[k] = "not_converged"
        residuals_ok = False
    probes_ok: bool | None = None
    variation: list[float] = []
    if probe_speed is not None and len(probe_speed) >= 2:
        w = probe_speed[-window:]
        mean = np.abs(w.mean(axis=0))
        variation = list(((w.max(axis=0) - w.min(axis=0)) / np.where(mean > 1e-6, mean, 1e-6)).astype(float))
        probes_ok = bool(len(probe_speed) >= window and max(variation) <= rel_tol)
        if len(probe_speed) < window:
            reasons.append(f"fewer probe samples ({len(probe_speed)}) than window ({window})")
        elif not probes_ok:
            reasons.append(f"monitor speed varies by {max(variation):.2%} over last {window} iterations")
    else:
        reasons.append("no probe data")
    cont = log.continuity_local[-1] if log.continuity_local else None
    continuity_ok = cont is not None and cont <= max_cont
    if not continuity_ok:
        reasons.append(f"continuity error {cont} > {max_cont}")
    if log.fatal:
        reasons.append("FOAM FATAL in solver log")
    converged = residuals_ok and bool(probes_ok) and continuity_ok and not log.fatal
    return ConvergenceReport(converged, residuals_ok, probes_ok, continuity_ok, finals,
                             variation, len(log.iterations), reasons, status, notes)


def abl_profile_check(heights: np.ndarray, speeds: np.ndarray, abl: ABLProfile) -> list[dict[str, float]]:
    """Compare sampled horizontal speed with the theoretical inlet profile."""
    theory = abl.velocity(heights)
    return [
        {"z": float(z), "U_sim": float(u), "U_theory": float(t),
         "rel_error": float((u - t) / t) if t > 0 else float("nan")}
        for z, u, t in zip(heights, speeds, theory)
    ]
