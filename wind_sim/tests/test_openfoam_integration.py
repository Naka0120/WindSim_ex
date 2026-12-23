"""Integration tests that need a working OpenFOAM (run with ``pytest -m openfoam``).

Uses a deliberately coarse variant of minimal_box so that it finishes in minutes.
"""

from pathlib import Path

import pytest

from windhazard.config import load_config
from windhazard.pipeline import run

ROOT = Path(__file__).resolve().parents[1]

pytestmark = pytest.mark.openfoam


@pytest.fixture(autouse=True)
def _remove_own_test_outputs():
    """The pipeline refuses to overwrite outputs of another configuration. These tests reuse their
    region names (itest_*), so their own previous outputs (and only those) are removed first."""
    for sub in ("maps", "fields", "reports"):
        for p in (ROOT / "outputs" / sub).glob("itest_*"):
            if p.is_file():
                p.unlink()
    yield


@pytest.fixture
def coarse_cfg():
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    cfg.target.region_name = "itest_coarse"
    cfg.mesh.base_cell_size = 10.0
    cfg.mesh.first_cell_height = 1.0
    cfg.mesh.vertical_cells = 20
    cfg.mesh.building_level = (1, 1)
    cfg.mesh.refinement_boxes = []
    cfg.solver.max_iterations = 300
    cfg.solver.write_interval = 300
    cfg.solver.convergence.probe_window = 50
    cfg.openfoam.n_procs = 1
    cfg.openfoam.retrieve_fields = False
    cfg.solver.averaging.enabled = False
    return cfg


def test_detect_and_mesh(coarse_cfg):
    (res,) = run(coarse_cfg, stages=("case", "mesh"))
    assert res["status"] == "meshed"
    assert res["mesh_check"]["ok"]


def test_full_coarse_pipeline(coarse_cfg):
    (res,) = run(coarse_cfg)
    # a 300-iteration coarse run need not converge, but every stage must work
    assert res["status"] in ("completed", "completed_not_converged")
    assert res["post"]["V_stats"]["max"] > 0
    assert Path(res["post"]["files"]["png"]).exists()


def test_coarse_iteration_averaging(coarse_cfg):
    coarse_cfg.target.region_name = "itest_coarse_avg"
    coarse_cfg.solver.averaging.enabled = True
    coarse_cfg.solver.averaging.spinup_iterations = 150
    coarse_cfg.solver.averaging.average_iterations = 150
    (res,) = run(coarse_cfg)
    assert res["post"]["method"] == "iteration_average"
    assert "averaging" in res and res["averaging"]["window_first"] > 150
    assert Path(res["post"]["files"]["png_sigma"]).exists()
    assert Path(res["post"]["files"]["png_caution"]).exists()


def test_coarse_monitors_storage(coarse_cfg):
    """Monitor points (mesh fluid check, every-iteration record), kept iterations surviving the
    purge in a parallel run, plane snapshots and the disk preflight - end to end."""
    import json

    from windhazard.cfd.runner import make_runner

    c = coarse_cfg
    c.target.region_name = "itest_coarse_monstore"
    c.monitoring.enabled = True
    c.monitoring.max_points = 20
    c.openfoam.n_procs = 2
    c.solver.write_interval = 50
    c.solver.residual_control_factor = None          # run all 300 iterations
    c.storage.keep_latest = 1
    c.storage.keep_iterations = [100]
    c.storage.plane_snapshot_interval = 50
    c.storage.disk_check_interval_s = 1.0
    c.storage.min_free_disk_gb_host = 1.0
    c.storage.min_free_disk_gb_vm = 0.5
    c.storage.keep_decomposed = True
    (res,) = run(c)
    assert res["status"] in ("completed", "completed_not_converged")
    from windhazard.pipeline import case_dir_for

    case = case_dir_for(c, 270.0)
    mon = res["monitors"]
    assert mon["n_points"] > 0 and "actual mesh" in mon["method"] and mon["use_for_convergence"] is False
    assert res["storage_preflight"]["ok"]
    assert res["storage_solver"]["kept"] == [100.0] and res["storage_solver"]["missing_kept"] == []
    purged = sorted(t for e in res["storage_solver"]["events"] for t in e.get("purged", []))
    assert purged == [50.0, 150.0, 200.0, 250.0]
    u = (case / "postProcessing/monitors/0/U").read_text().splitlines()
    times = [float(ln.split()[0]) for ln in u if ln.strip() and not ln.startswith("#")]
    assert times == [float(t) for t in range(0, 301)]       # every iteration (0 = initial field)
    snaps = sorted(int(p.name) for p in (case / "postProcessing/sample_snapshots").iterdir())
    assert snaps == list(range(0, 301, 50))                  # 0 = initial field
    assert res["monitoring"]["n_points"] == mon["n_points"]
    oc = c.openfoam
    r = make_runner(oc.runner, oc.instance, oc.remote_workdir)
    remote = r.case_path(case)
    listing = r.shell_capture(f"ls {remote}").split()
    assert "100" in listing and "300" in listing        # kept iteration reconstructed, latest time
    assert not any(t in listing for t in ("150", "200", "250"))
    p0 = r.shell_capture(f"ls {remote}/processor0").split()
    assert sorted(x for x in p0 if x != "constant") == ["0", "100", "300"]   # kept + latest only
    meta = json.loads((case / "windhazard_case.json").read_text())
    assert meta["monitors"]["fluid_check"]["n_used"] == mon["n_points"]


def test_coarse_restart_continuation(coarse_cfg):
    """Continue a saved parallel run in a new case: identical mesh/BC/numerics required, source
    untouched (SHA-256 before/after), max-|U| check active from the first restart iteration,
    monitors/snapshots recorded, outputs labelled with the iteration range."""
    import copy

    from windhazard.cfd.runner import make_runner
    from windhazard.pipeline import PipelineError, Restart, case_dir_for

    base = coarse_cfg
    base.target.region_name = "itest_coarse_rs"
    base.openfoam.n_procs = 2
    base.solver.max_iterations = 100
    base.solver.write_interval = 50
    base.solver.residual_control_factor = None
    base.storage.keep_decomposed = True
    (r0,) = run(base)
    src = case_dir_for(base, 270.0).name
    oc = base.openfoam
    r = make_runner(oc.runner, oc.instance, oc.remote_workdir)
    sha = f"cd {oc.remote_workdir}/{src} && find . -type f | sort | xargs -d '\\n' sha256sum | sha256sum"
    before = r.shell_capture(sha)

    cont = copy.deepcopy(base)
    cont.monitoring.enabled = True
    cont.monitoring.max_points = 10
    cont.storage.plane_snapshot_interval = 10
    # numerics changed -> refused before anything is created
    bad = copy.deepcopy(cont)
    bad.solver.relaxation["p"] = 0.2
    with pytest.raises(PipelineError, match="restart refused"):
        run(bad, stages=("case",), restart=Restart(src, 100, 150))
    tgt = case_dir_for(cont, 270.0)
    assert tgt.name != src
    import shutil                                                # this test's own target from a previous run
    shutil.rmtree(tgt, ignore_errors=True)
    r.shell_capture(f"rm -rf {oc.remote_workdir}/{tgt.name}")
    (res,) = run(cont, stages=("case", "solve", "post"), restart=Restart(src, 100, 150))
    assert r.shell_capture(sha) == before                       # source case unchanged
    assert res["restart"]["start_time"] == 100 and res["mesh_check"]["ok"]
    w = res["divergence_watch_solver"]
    # active from the start: the restart field itself is checked before iteration 101
    assert w["speed_check_after_iterations"] == 0 and w["first_speed_check"]["iteration"] == "initial_field"
    assert w["n_speed_checks"] >= 50
    assert w["start_iteration"] == "101" and w["last_iteration"] == "150"
    assert res["storage_solver"]["resources"]["samples"] >= 1
    u = (tgt / "postProcessing/monitors/100/U").read_text().splitlines()
    ts = [float(ln.split()[0]) for ln in u if ln.strip() and not ln.startswith("#")]
    assert ts[0] <= 101 and ts[-1] == 150
    snaps = sorted(int(p.name) for p in (tgt / "postProcessing/sample_snapshots").iterdir())
    assert snaps[-1] == 150 and 110 in snaps
    assert "_it101-150" in res["post"]["files"]["png"]


def test_coarse_mesh_copy_and_snapshot_start(coarse_cfg):
    """New run (new initial fields) on the mesh of an existing case: only z0 changed; mesh-defining
    files and frame/direction/grid identical (SHA-256), mesh hard-linked and verified, checkMesh,
    source unchanged; refused when the mesh would differ. Evaluation-plane snapshots only from
    storage.plane_snapshot_start while monitors/residuals run from the start."""
    import copy
    import shutil

    from windhazard.cfd.runner import make_runner
    from windhazard.pipeline import MeshCopyRefused, MeshSource, case_dir_for

    base = coarse_cfg
    base.target.region_name = "itest_coarse_msrc"
    base.openfoam.n_procs = 2
    src_case = case_dir_for(base, 270.0)
    oc = base.openfoam
    r = make_runner(oc.runner, oc.instance, oc.remote_workdir)
    if not (src_case / "logs" / "log.checkMesh").exists():
        run(base, stages=("case", "mesh"))
    src = src_case.name
    sha = f"cd {oc.remote_workdir}/{src} && find constant/polyMesh -type f | sort | xargs -d '\\n' sha256sum | sha256sum"
    before = r.shell_capture(sha)

    var = copy.deepcopy(base)
    var.target.region_name = "itest_coarse_mcopy"
    var.wind.roughness_length = 0.1
    var.solver.max_iterations = 300
    var.solver.write_interval = 100
    var.solver.residual_control_factor = None
    var.monitoring.enabled = True
    var.monitoring.max_points = 6
    var.storage.plane_snapshot_interval = 50
    var.storage.plane_snapshot_start = 151
    var.output.label_suffix = "z0_0p1"
    # a mesh-relevant change is refused and leaves nothing behind
    bad = copy.deepcopy(var)
    bad.mesh.base_cell_size *= 1.1
    bad_case = case_dir_for(bad, 270.0)
    with pytest.raises(MeshCopyRefused, match="differ"):
        run(bad, stages=("case", "mesh"), mesh_from=MeshSource(src))
    assert not bad_case.exists()
    tgt = case_dir_for(var, 270.0)
    shutil.rmtree(tgt, ignore_errors=True)
    r.shell_capture(f"rm -rf {oc.remote_workdir}/{tgt.name}")
    (res,) = run(var, mesh_from=MeshSource(src))
    assert r.shell_capture(sha) == before                       # source mesh unchanged
    ms = res["mesh_source"]
    assert ms["source"] == src and ms["source_unchanged_after_copy"] and ms["n_cells"] == ms["source_n_cells"]
    assert "system/snappyHexMeshDict" in ms["identical_files_checked"]
    assert res["mesh_check"]["ok"] and res["mesh_check"]["copied_from"] == src
    assert res["abl"]["z0"] == 0.1
    assert not (tgt / "logs" / "log.snappyHexMesh").exists()     # not meshed again
    snaps = sorted(int(p.name) for p in (tgt / "postProcessing/sample_snapshots").iterdir())
    assert snaps == [200, 250, 300]
    ps = res["plane_snapshots"]
    assert ps["complete"] and ps["n_expected"] == 3 and ps["start"] == 151
    u = (tgt / "postProcessing/monitors/0/U").read_text().splitlines()
    ts = [float(ln.split()[0]) for ln in u if ln.strip() and not ln.startswith("#")]
    assert ts[0] <= 1 and ts[-1] == 300                          # monitors from the start
    assert res["divergence_watch_solver"]["n_speed_checks"] >= 250
    assert res["post"]["files"]["png"].endswith("_z0_0p1_1p5m.png")
