"""Parsers are tested against hand-written excerpts in the OpenFOAM log format
(synthetic fixtures, not real run output)."""

import numpy as np
import pytest

from windhazard.cfd.abl import ABLProfile
from windhazard.cfd.checks import (abl_profile_check, assess_convergence, parse_checkmesh, parse_probes,
                                   parse_solver_log)

CHECKMESH_OK = """
Mesh stats
    points:           123
    cells:            295330
Checking geometry...
    Mesh non-orthogonality Max: 48.21 average: 4.5
    Non-orthogonality check OK.
    Max skewness = 1.93 OK.

Mesh OK.

End
"""

CHECKMESH_BAD = """
    cells:            1000
    Mesh non-orthogonality Max: 88.1 average: 9
 ***Number of non-orthogonality errors: 12.
    Max skewness = 5.2 OK.

Failed 1 mesh checks.
"""

SOLVER_LOG = """
Time = 1s

smoothSolver:  Solving for Ux, Initial residual = 1, Final residual = 0.01, No Iterations 2
smoothSolver:  Solving for Uy, Initial residual = 0.5, Final residual = 0.01, No Iterations 2
smoothSolver:  Solving for Uz, Initial residual = 0.7, Final residual = 0.01, No Iterations 2
GAMG:  Solving for p, Initial residual = 1, Final residual = 0.05, No Iterations 10
time step continuity errors : sum local = 0.01, global = 1e-5, cumulative = 1e-5
smoothSolver:  Solving for epsilon, Initial residual = 0.2, Final residual = 0.001, No Iterations 2
smoothSolver:  Solving for k, Initial residual = 1, Final residual = 0.01, No Iterations 2

Time = 2s

smoothSolver:  Solving for Ux, Initial residual = 2e-6, Final residual = 1e-8, No Iterations 2
smoothSolver:  Solving for Uy, Initial residual = 3e-6, Final residual = 1e-8, No Iterations 2
smoothSolver:  Solving for Uz, Initial residual = 1e-6, Final residual = 1e-8, No Iterations 2
GAMG:  Solving for p, Initial residual = 5e-5, Final residual = 1e-7, No Iterations 10
GAMG:  Solving for p, Initial residual = 9e-1, Final residual = 1e-7, No Iterations 10
time step continuity errors : sum local = 1e-7, global = 1e-9, cumulative = 1e-5
smoothSolver:  Solving for epsilon, Initial residual = 4e-6, Final residual = 1e-8, No Iterations 2
smoothSolver:  Solving for k, Initial residual = 5e-6, Final residual = 1e-8, No Iterations 2

SIMPLE solution converged in 2 iterations

End
"""

THR = {"p": 1e-4, "U": 1e-5, "k": 1e-5, "epsilon": 1e-5}


def test_checkmesh_ok():
    m = parse_checkmesh(CHECKMESH_OK)
    assert m.ok and m.n_cells == 295330 and m.max_non_orthogonality == 48.21 and m.max_skewness == 1.93


def test_checkmesh_failure():
    m = parse_checkmesh(CHECKMESH_BAD)
    assert not m.ok and m.failed_checks == 1 and m.flagged_lines


def test_solver_log_parsing():
    s = parse_solver_log(SOLVER_LOG)
    assert s.iterations == [1.0, 2.0]
    assert s.residuals["p"] == [1.0, 5e-5]          # first p solve per iteration
    assert s.residuals["U"] == [1.0, 3e-6]          # max of components
    assert s.continuity_local[-1] == 1e-7
    assert s.solver_converged and s.completed and not s.fatal


def test_convergence_requires_stable_probes():
    s = parse_solver_log(SOLVER_LOG)
    stable = np.full((300, 3), 10.0)
    rep = assess_convergence(s, THR, stable, 200, 0.01, 1e-3)
    assert rep.converged, rep.reasons
    drifting = np.linspace(5, 10, 300)[:, None] * np.ones((1, 3))
    rep = assess_convergence(s, THR, drifting, 200, 0.01, 1e-3)
    assert not rep.converged and rep.residuals_ok and rep.probes_ok is False


def test_convergence_fails_on_residuals():
    s = parse_solver_log(SOLVER_LOG.split("Time = 2s")[0])
    rep = assess_convergence(s, THR, np.full((300, 3), 10.0), 200, 0.01, 1e-3)
    assert not rep.converged and not rep.residuals_ok


def test_parse_probes(tmp_path):
    p = tmp_path / "U"
    p.write_text("# Probe 0 (0 0 1.5)\n# Probe 1 (1 0 1.5)\n#   Time\n"
                 "1  (1 2 3)  (4 5 6)\n2  (1.5 0 0)  (0 -2e-1 1e+0)\n")
    t, v = parse_probes(p)
    assert t.tolist() == [1.0, 2.0] and v.shape == (2, 2, 3) and v[1, 1, 1] == -0.2


def test_abl_profile_check():
    abl = ABLProfile(20.0, 10.0, 0.05)
    z = np.array([1.5, 10.0])
    out = abl_profile_check(z, abl.velocity(z) * 1.05, abl)
    assert [round(o["rel_error"], 6) for o in out] == [0.05, 0.05]


def _plateau_log(n=300, eps=3.01e-2):
    blocks = []
    for i in range(1, n + 1):
        blocks.append(
            f"Time = {i}s\n"
            "smoothSolver:  Solving for Ux, Initial residual = 1e-7, Final residual = 1e-9, No Iterations 1\n"
            "smoothSolver:  Solving for Uy, Initial residual = 1e-7, Final residual = 1e-9, No Iterations 1\n"
            "smoothSolver:  Solving for Uz, Initial residual = 1e-7, Final residual = 1e-9, No Iterations 1\n"
            "GAMG:  Solving for p, Initial residual = 1e-6, Final residual = 1e-8, No Iterations 2\n"
            "time step continuity errors : sum local = 1e-8, global = 1e-10, cumulative = 1e-6\n"
            f"smoothSolver:  Solving for epsilon, Initial residual = {eps}, Final residual = 1e-4, No Iterations 1\n"
            "smoothSolver:  Solving for k, Initial residual = 1e-7, Final residual = 1e-9, No Iterations 1\n")
    return parse_solver_log("\n".join(blocks))


def test_plateau_accepted_only_with_stationary_probe():
    s = _plateau_log()
    speed = np.full((300, 3), 10.0)
    eps_stable = np.full((300, 3), 0.5)
    rep = assess_convergence(s, THR, speed, 200, 0.01, 1e-3, ["epsilon"], 1e-3, {"epsilon": eps_stable})
    assert rep.converged and rep.residual_status["epsilon"] == "plateau_stationary" and rep.notes
    eps_drift = np.linspace(0.3, 0.6, 300)[:, None] * np.ones((1, 3))
    rep = assess_convergence(s, THR, speed, 200, 0.01, 1e-3, ["epsilon"], 1e-3, {"epsilon": eps_drift})
    assert not rep.converged and rep.residual_status["epsilon"] == "not_converged"
    # without the plateau allowance the same log fails
    rep = assess_convergence(s, THR, speed, 200, 0.01, 1e-3)
    assert not rep.converged


def test_load_probes_concatenates_restarts(tmp_path):
    from windhazard.cfd.checks import load_probes
    for start, rows in (("0", [(1, 1.0), (2, 2.0), (3, 3.0)]), ("2", [(3, 30.0), (4, 40.0)])):
        d = tmp_path / "postProcessing" / "probes" / start
        d.mkdir(parents=True)
        (d / "U").write_text("# Probe 0 (0 0 1)\n#  Time\n" + "".join(f"{t} ({v} 0 0)\n" for t, v in rows))
    t, v = load_probes(tmp_path, "U", vector=True)
    assert t.tolist() == [1, 2, 3, 4] and v[:, 0, 0].tolist() == [1.0, 2.0, 30.0, 40.0]


def test_assess_averaging():
    from windhazard.cfd.checks import assess_averaging
    # the averaging window must span many oscillation periods (~10 per half here);
    # with only ~3 periods per half the incomplete cycle alone biases the halves by >2 %
    n = 1000
    s = _plateau_log(n=n)
    times = np.arange(1, n + 1, dtype=float)
    rng = np.random.default_rng(1)
    osc = 6 + 2 * np.sin(times / 7.0)[:, None] + 0.1 * rng.standard_normal((n, 3))
    rep = assess_averaging(s, times, osc, 100, 0.02, 1e-3)
    assert rep.stationary, rep.reasons
    drift = osc + np.linspace(0, 3, n)[:, None]
    rep = assess_averaging(s, times, drift, 100, 0.02, 1e-3)
    assert not rep.stationary and "window halves" in rep.reasons[0]


def test_detect_divergence():
    from windhazard.cfd.runner import detect_divergence

    ok = ("smoothSolver:  Solving for Ux, Initial residual = 0.0005, Final residual = 3e-05, No Iterations 3\n"
          "time step continuity errors : sum local = 4.6e-06, global = -2.7e-08, cumulative = 3.1e-05\n")
    assert detect_divergence(ok) is None
    assert "continuity" in detect_divergence(ok.replace("4.6e-06", "1462.0415"))
    assert "NaN" in detect_divergence("GAMG:  Solving for p, Initial residual = nan, Final residual = nan")
    assert detect_divergence("time step continuity errors : sum local = nan, global = nan") is not None


def test_detect_divergence_max_speed():
    from windhazard.cfd.runner import detect_divergence

    log = ("Time = 2369s\nvolFieldValue maxSpeed write:\n"
           "    maxMag(all) of U = 40.1 at location (521.8 316.7 146.2) in cell 12\n"
           "Time = 2370s\nvolFieldValue maxSpeed write:\n"
           "    maxMag(all) of U = 117.3 at location (530.6 353.2 16.4) in cell 34\n")
    assert detect_divergence(log) is None                         # speed check off by default
    assert detect_divergence(log, max_speed=200.0) is None
    r = detect_divergence(log, max_speed=110.8)
    assert "117.3" in r and "(530.6 353.2 16.4)" in r and "iteration 2370" in r
    # iteration carried across chunks
    st: dict = {}
    assert detect_divergence("Time = 5s\n", 10.0, st) is None
    assert "iteration 5" in detect_divergence("    maxMag(all) of U = nan at location (0 0 0) in cell 1\n", 10.0, st)


def test_divergence_speed_threshold_usj():
    from pathlib import Path
    from windhazard.cfd.abl import ABLProfile
    from windhazard.config import load_config
    from windhazard.pipeline import divergence_speed_threshold

    cfg = load_config(Path(__file__).resolve().parents[1] / "config" / "usj.yaml")
    abl = ABLProfile(u_ref=20.0, z_ref=10.0, z0=0.05, d=0.0, kappa=0.41, cmu=0.09)

    class D:  # only zmin/zmax are used
        zmin, zmax = 0.0, 894.354
    t = divergence_speed_threshold(cfg, abl, D())
    assert t["inflow_speed_at_domain_top"] == pytest.approx(36.9, abs=0.1)
    assert t["max_speed"] == pytest.approx(3 * t["inflow_speed_at_domain_top"])


def test_detect_divergence_speed_grace_period():
    from windhazard.cfd.runner import detect_divergence

    start = "".join(f"Time = {t}s\n    maxMag(all) of U = {u} at location (1 2 3) in cell 1\n"
                    for t, u in ((1, 34.2), (2, 136.5), (3, 114.9), (6, 114.8)))
    assert detect_divergence(start, max_speed=110.8, speed_after=50) is None      # start-up transient
    assert "iteration 2" in detect_divergence(start, max_speed=110.8, speed_after=0)
    later = "Time = 60s\n    maxMag(all) of U = 117.3 at location (530.6 353.2 16.4) in cell 34\n"
    st: dict = {}
    assert detect_divergence(start, 110.8, st, 50) is None
    assert "iteration 60" in detect_divergence(later, 110.8, st, 50)
    # NaN is never subject to the grace period
    assert detect_divergence("Time = 1s\nGAMG:  Solving for p, Initial residual = nan, Final residual = nan",
                             110.8, {}, 50) is not None
