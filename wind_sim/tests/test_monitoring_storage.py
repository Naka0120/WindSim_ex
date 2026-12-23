"""Automatic monitor points, storage (purge / keep / disk estimate / archive verification),
and map drawing (wind arrow outside the map, caution area)."""
import io
import math
import tarfile
from pathlib import Path

import numpy as np
import pytest
from shapely.geometry import Point, box

from windhazard.cfd.abl import local_to_cfd_angle
from windhazard.cfd.case_builder import FoamInstall, build_case
from windhazard.cfd.domain import build_domain
from windhazard.cfd.monitoring import (MonitorPoint, monitor_statistics, parse_probe_check,
                                       plan_monitor_points, to_cfd)
from windhazard.config import ConfigError, MonitoringConfig, load_config
from windhazard.geometry import build_site
from windhazard.geometry.citygml import extrude
from windhazard.geometry.model import Building, SiteModel
from windhazard.pipeline import make_abl
from windhazard.storage import (GB, RunStorageGuard, check_free_space, estimate_run_disk,
                                parse_manifests, times_to_purge, verify_tar_stream)

ROOT = Path(__file__).resolve().parents[1]


def _bld(name, poly, h):
    return Building(name, extrude(poly, -1.0, h), poly, h, "test")


def _site():
    # evaluation area: [-100, 100]^2. Inside: a (50 m) and b (20 m) with a 4 m gap, c (60 m)
    # with a 4 m wide notch. Outside: d (80 m, tall) with a notch, e (10 m, low) with a notch.
    a = _bld("a", box(-60, -10, -40, 10), 50.0)
    b = _bld("b", box(-36, -10, -16, 10), 20.0)
    c = _bld("c", box(20, -20, 60, 10).difference(box(28, 0, 32, 10)), 60.0)
    d = _bld("d", box(200, 0, 240, 30).difference(box(208, 20, 212, 30)), 80.0)
    e = _bld("e", box(200, -100, 240, -70).difference(box(208, -80, 212, -70)), 10.0)
    return SiteModel([a, b, c, d, e]), box(-100, -100, 100, 100)


def test_plan_categories_inside_and_tall_outside():
    site, ea = _site()
    opts = MonitoringConfig(enabled=True, n_tallest_buildings=3, min_spacing_m=5.0)
    plan = plan_monitor_points(site, ea, 270.0, 1.5, opts)
    pts = plan.points
    cats = {p.category for p in pts}
    assert {"narrow_spaces", "corners", "wakes", "open"} <= cats
    narrow = [p for p in pts if p.category == "narrow_spaces"]
    xy = {(round(p.x), round(p.y)) for p in narrow}
    assert (-38, 0) in xy                                    # the 4 m gap between a and b
    assert any(abs(p.x - 30) < 1 and 0 < p.y < 10 for p in narrow)   # notch of c
    assert any(abs(p.x - 210) < 1 and 20 < p.y < 30 for p in narrow)  # notch of the tall outside building
    assert not any(p.x > 150 and p.y < -50 for p in pts)     # low outside building: not monitored
    # narrow spaces also at fractions of the building height
    hs = sorted(p.z_agl for p in narrow if abs(p.x - 30) < 1)
    assert hs == pytest.approx([1.5, 30.0, 54.0])
    # never inside a building below its roof
    for p in pts:
        for b in site.buildings:
            assert not (b.footprint.contains(Point(p.x, p.y)) and p.z_agl < b.height)
    # wakes are downstream (+x for a west wind) of the buildings
    for p in (p for p in pts if p.category == "wakes"):
        assert p.x > -16
    assert len(pts) <= opts.max_points and plan.stats["use_for_convergence"] is False


def test_plan_limits_spacing_and_direction():
    site, ea = _site()
    opts = MonitoringConfig(enabled=True, max_points=12, min_spacing_m=15.0, outside_evaluation_area=False)
    plan = plan_monitor_points(site, ea, 0.0, 1.5, opts)          # north wind
    assert len(plan.points) <= round(12 * 1.3)                     # max_points + reserve for the mesh check
    assert plan.stats["max_points"] == 12
    assert all(p.inside_evaluation_area for p in plan.points)
    locs = {(p.x, p.y) for p in plan.points}
    for (x1, y1) in locs:
        for (x2, y2) in locs:
            if (x1, y1) != (x2, y2):
                assert math.hypot(x1 - x2, y1 - y2) >= 15.0 - 1e-9
    wakes = [p for p in plan.points if p.category == "wakes"]
    assert all(p.y < -10 for p in wakes)                           # downstream = south for a north wind
    # CFD frame: the flow is +x, so a point 10 m downstream (south) maps to x = +10
    (c,) = to_cfd([MonitorPoint("t", "t", 0.0, -10.0, 1.5, True, "t")], local_to_cfd_angle(0.0))
    assert c[0] == pytest.approx(10.0) and c[1] == pytest.approx(0.0, abs=1e-9) and c[2] == 1.5


def test_plan_from_preliminary_result(tmp_path):
    site, ea = _site()
    csv = tmp_path / "prev.csv"
    rows = ["x_local_m,y_local_m,V_m_s,sigma_V_iter_m_s"]
    for x in range(-90, 91, 10):
        for y in range(-90, 91, 10):
            v = 3.0 + (8.0 if (x, y) == (0, 50) else 0.0)
            s = 0.9 if (x, y) == (-80, -80) else 0.01
            rows.append(f"{x},{y},{v},{s}")
    csv.write_text("\n".join(rows) + "\n")
    opts = MonitoringConfig(enabled=True, preliminary_result=str(csv), n_high_speed=2, n_high_sigma=1,
                            categories={"narrow_spaces": False, "corners": False, "wakes": False, "open": False,
                                        "high_speed": True, "high_sigma": True})
    plan = plan_monitor_points(site, ea, 270.0, 1.5, opts)
    hs = [p for p in plan.points if p.category == "high_speed"]
    sg = [p for p in plan.points if p.category == "high_sigma"]
    assert (hs[0].x, hs[0].y) == (0.0, 50.0) and len(hs) == 2
    assert (sg[0].x, sg[0].y) == (-80.0, -80.0) and sg[0].source == "preliminary_result"


def test_use_for_convergence_must_stay_false():
    with pytest.raises(ValueError):
        MonitoringConfig(use_for_convergence=True)


def test_parse_probe_check_and_statistics():
    txt = ("# Probe 0 (1 2 3)\n# Probe 1 (0 0 -5)\n# Time 0 1\n"
           "0               0               -1.7976931e+307   0\n")
    assert parse_probe_check(txt) == [True, False, True]
    t = np.arange(1, 101, dtype=float)
    U = np.zeros((100, 2, 3))
    U[:, 0, 0] = 5 + np.sin(t)         # oscillating
    U[:, 1, 0] = 2.0                   # steady
    st = monitor_statistics(t, U, [{"name": "a"}, {"name": "b"}], 51, 0.5)
    assert st["n_iterations"] == 50 and st["points"][1]["std"] == 0.0
    assert st["points"][0]["std"] > 0.5 and st["n_std_above_threshold"] == 1
    assert "pseudo-time" in st["note"]


def test_case_builder_monitors_purge_and_snapshots(tmp_path):
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    cfg.monitoring.enabled = True
    cfg.storage.keep_iterations = [cfg.solver.write_interval * 2]
    cfg.storage.plane_snapshot_interval = 50
    site = build_site(cfg.geometry)
    phi = local_to_cfd_angle(270)
    dom = build_domain(cfg, site, phi)
    plan = plan_monitor_points(site, box(-100, -100, 100, 100), 270.0, 1.5, cfg.monitoring)
    for flavor, ver in (("foundation", "13"), ("esi", "v2406")):
        case = tmp_path / flavor
        meta = build_case(case, cfg, dom, FoamInstall(flavor, ver, "/x"), make_abl(cfg), monitors=plan, phi=phi)
        ctrl = (case / "system/controlDict").read_text()
        assert "purgeWrite      0;" in ctrl                      # keep iterations: solver does not purge
        assert "monitors" in ctrl and '#include        "monitorLocations"' in ctrl
        assert "sample_snapshots" in ctrl and "writeInterval       50;" in ctrl
        assert "sample_eval" in ctrl                                # final sample unchanged
        locs = (case / "system/monitorLocations").read_text()
        assert locs.startswith("probeLocations") and locs.count("(") - 1 == len(meta["monitors"]["points"])
        assert meta["monitors"]["use_for_convergence"] is False and meta["storage"]["purge_write"] == 0
    cfg.storage.keep_iterations = []
    cfg.storage.keep_latest = 3
    build_case(tmp_path / "k", cfg, dom, FoamInstall("foundation", "13", "/x"), make_abl(cfg))
    assert "purgeWrite      3;" in (tmp_path / "k/system/controlDict").read_text()


def test_keep_iterations_must_be_write_times(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text(f"extends: {ROOT / 'config' / 'minimal_box.yaml'}\nstorage:\n  keep_iterations: [123]\n")
    with pytest.raises(ConfigError):
        load_config(p)


def test_times_to_purge_keeps_latest_and_kept():
    written = [0, 2000, 2050, 2100, 2150, 2200, 2250, 2300]
    assert times_to_purge(written, 2000, 2, {2100}) == [2050, 2150, 2200]
    assert times_to_purge(written, 2000, 1, set()) == [2050, 2100, 2150, 2200, 2250]
    assert times_to_purge([0, 50], 0, 1, set()) == []


class _FakeRunner:
    def __init__(self, times, free):
        self.times, self.free, self.cmds = list(times), free, []

    def shell_capture(self, cmd, timeout=120):
        self.cmds.append(cmd)
        if cmd.startswith("ls -1"):
            return "\n".join(f"{t:g}" for t in self.times) + "\nconstant\n"
        if cmd.startswith("df "):
            return f"{self.free}\n"
        if "rm -rf" in cmd:
            for t in list(self.times):
                if f" {t:g}" in cmd.split("rm -rf", 1)[1] + " ":
                    self.times.remove(t)
        return ""


def test_storage_guard_purges_and_stops(tmp_path):
    r = _FakeRunner([0, 2000, 2050, 2100, 2150, 2200], 50 * GB)
    g = RunStorageGuard(r, "/c", tmp_path, 4, keep_latest=1, keep_iterations=[2100], purge_by_guard=True,
                        min_free_vm_gb=2.0, min_free_host_gb=0.0, check_interval_s=0.0)
    assert g({"start": "2001", "time": "2201"}) is None
    assert sorted(r.times) == [0, 2000, 2100, 2200]                # 2050, 2150 purged; kept and latest stay
    fin = g.finish()
    assert fin["kept"] == [2100.0] and fin["missing_kept"] == []
    r.free = 1 * GB
    assert "VM free disk" in g({"start": "2001", "time": "2251"})


def test_disk_estimate_and_preflight():
    est = estimate_run_disk(n_cells=2_588_895, n_procs=4, write_format="binary", n_iterations=1000,
                            write_interval=50, keep_latest=2, n_keep=4, plane_snapshot_interval=50,
                            plane_points=95_626, n_probe_points=1000, n_probe_scalars=7, retrieve_fields=True)
    # measured on USJ: one write 235 MB incl. div(phi); estimate without div(phi) ~ 220 MB
    assert 200e6 < est["bytes_per_write"] < 240e6
    assert est["vm_bytes"] > est["host_bytes"] > 0
    assert check_free_space(est, 50 * GB, 50 * GB, 2, 5) == []
    why = check_free_space(est, int(est["vm_bytes"]) + GB, 50 * GB, 2, 5)
    assert len(why) == 1 and why[0].startswith("VM")


def test_snapshot_interval_default_and_estimate():
    from windhazard.config import StorageConfig
    assert StorageConfig().plane_snapshot_interval == 20
    kw = dict(n_cells=2_588_895, n_procs=4, write_format="binary", n_iterations=1000, write_interval=500,
              keep_latest=2, n_keep=0, plane_points=95_626, n_probe_points=150, n_probe_scalars=7,
              retrieve_fields=True)
    e20 = estimate_run_disk(plane_snapshot_interval=20, **kw)
    e50 = estimate_run_disk(plane_snapshot_interval=50, **kw)
    off = estimate_run_disk(plane_snapshot_interval=None, **kw)
    # incl. the sample at the start time
    assert (e20["plane_snapshots"], e50["plane_snapshots"], off["plane_snapshots"]) == (51, 21, 0)
    # snapshot share scales with (n/N + 1) on both the VM and the host
    per = 95_626 * 110.0
    assert abs((e20["host_bytes"] - off["host_bytes"]) - 51 * per) < 1
    assert abs((e20["vm_bytes"] - e50["vm_bytes"]) - 30 * per) < 1


def _tar(entries):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tf:
        for kind, name, arg in entries:
            ti = tarfile.TarInfo(name)
            if kind == "dir":
                ti.type = tarfile.DIRTYPE; tf.addfile(ti)
            elif kind == "file":
                ti.size = len(arg); tf.addfile(ti, io.BytesIO(arg))
            elif kind == "sym":
                ti.type = tarfile.SYMTYPE; ti.linkname = arg; tf.addfile(ti)
            elif kind == "hard":
                ti.type = tarfile.LNKTYPE; ti.linkname = arg; tf.addfile(ti)
    buf.seek(0)
    return buf


def test_verify_tar_stream_files_links_dirs():
    import hashlib

    h = hashlib.sha256(b"abc").hexdigest()
    entries = [("dir", "c", None), ("dir", "c/p0", None), ("file", "c/p0/U", b"abc"),
               ("hard", "c/p0/U2", "c/p0/U"), ("sym", "c/p0/uni", "../../2000/uniform"),
               ("hard", "c/p0/uni2", "c/p0/uni")]
    files, links, dirs = parse_manifests(f"{h}  ./c/p0/U\n{h}  ./c/p0/U2\n",
                                         "c/p0/uni -> ../../2000/uniform\nc/p0/uni2 -> ../../2000/uniform\n",
                                         "c\nc/p0\n")
    assert verify_tar_stream(_tar(entries), files, links, dirs)["ok"]
    bad = dict(files); bad["c/p0/U"] = "0" * 64
    assert not verify_tar_stream(_tar(entries), bad, links, dirs)["ok"]           # hash mismatch
    assert not verify_tar_stream(_tar(entries), files, {**links, "c/p0/uni": "x"}, dirs)["ok"]  # link target
    assert not verify_tar_stream(_tar(entries), files, links, dirs | {"c/p1"})["ok"]  # missing dir
    assert not verify_tar_stream(_tar(entries[:-1]), files, links, dirs)["ok"]     # missing symlink


def test_map_arrow_outside_and_caution_maps(tmp_path):
    import matplotlib.pyplot as plt

    from windhazard.postprocessing.sample import EvalGrid
    from windhazard.visualization import maps

    grid = EvalGrid.from_bbox(-50, 50, -50, 50, 2.0)
    X, Y = grid.centers()
    speed = 5 + 0.05 * X
    flag = (np.hypot(X - 20, Y - 20) < 8)
    captured = {}
    orig = maps._finish

    def spy(fig, ax, *a, **k):
        captured["ax"] = ax
        captured["n_axes"] = len(fig.axes)
        orig(fig, ax, *a, **k)

    maps._finish = spy
    try:
        maps.write_png(tmp_path / "m.png", grid, speed, [box(-10, -10, 10, 10)], title="t", uref=20, zref=10,
                       eval_h=1.5, direction=225.0, hatch_mask=flag, caution_threshold=0.5)
        ax = captured["ax"]
        # nothing drawn on the map axes except the field, buildings and the caution overlay:
        assert not ax.texts and not ax.child_axes and ax.get_legend() is None
        maps.write_flag_png(tmp_path / "f.png", grid, flag, np.ones_like(flag), [box(-10, -10, 10, 10)],
                            title="t", uref=20, zref=10, direction=0.0, threshold=0.5)
    finally:
        maps._finish = orig
        plt.close("all")
    assert (tmp_path / "m.png").stat().st_size > 0 and (tmp_path / "f.png").stat().st_size > 0
    h = maps.caution_legend_handle(0.5)
    assert "σ_V > 0.5 m/s" in h.get_label() and "not turbulence" in h.get_label()


def test_delete_archived_only_after_verified_and_unchanged(tmp_path):
    import json as _json

    from windhazard.storage import StorageError, delete_archived

    class R:
        def __init__(self, newer=""):
            self.cmds, self.newer = [], newer

        def shell_capture(self, cmd, timeout=120):
            self.cmds.append(cmd)
            return self.newer if "-newermt" in cmd else ""

    v = tmp_path / "a.verify.json"
    base = {"workdir": "/w", "cases": ["c1", "c2"], "created": "2026-12-02 10:00:00"}
    v.write_text(_json.dumps({**base, "ok": False}))
    r = R()
    with pytest.raises(StorageError):
        delete_archived(r, v)
    assert not any("rm -rf" in c for c in r.cmds)
    v.write_text(_json.dumps({**base, "ok": True}))
    r = R(newer="c1/processor0/3050/U\n")
    with pytest.raises(StorageError):
        delete_archived(r, v)                              # changed after archiving
    assert not any("rm -rf" in c for c in r.cmds)
    r = R()
    assert delete_archived(r, v) == ["c1", "c2"]
    assert r.cmds[-1] == "cd /w && rm -rf c1 c2"


def test_speed_check_active_from_first_restart_iteration():
    from windhazard.cfd.runner import detect_divergence

    log = ("Time = 3001s\n    maxMag(all) of U = 38.9 at location (1 2 3) in cell 5\n"
           "Time = 3002s\n    maxMag(all) of U = 39.1 at location (4 5 6) in cell 6\n")
    st = {}
    assert detect_divergence(log, 110.8, st, speed_after=0) is None
    assert st["first_speed_check"]["iteration"] == "3001" and st["speed_checks"] == 2
    assert st["max_speed_seen"]["max_U"] == 39.1
    st = {}
    why = detect_divergence(log.replace("39.1", "120.0"), 110.8, st, speed_after=0)
    assert why and "iteration 3002" in why
    st = {}
    assert detect_divergence(log.replace("39.1", "120.0"), 110.8, st, speed_after=50) is None  # grace


def test_memory_guard_records_and_stops(tmp_path):
    class R(_FakeRunner):
        def __init__(self, avail, swap_free):
            super().__init__([0], 50 * GB)
            self.avail, self.swap_free = avail, swap_free

        def shell_capture(self, cmd, timeout=120):
            if cmd == "free -m":
                return (f"               total        used        free      shared  buff/cache   available\n"
                        f"Mem:            4900        4700         100           0         100        {self.avail}\n"
                        f"Swap:           2047         100        {self.swap_free}\n")
            return super().shell_capture(cmd, timeout)

    logf = tmp_path / "logs" / "resources.solver.csv"
    r = R(300, 1900)
    g = RunStorageGuard(r, "/c", tmp_path, 4, 1, [], False, 2.0, 0.0, check_interval_s=1e9,
                        min_free_memory_mb=100.0, resource_log=logf)
    assert g({"start": "3001", "time": "3001"}) is None
    r.avail, r.swap_free = 40, 30
    why = g({"start": "3001", "time": "3010"})
    assert why and "VM memory" in why
    fin = g.finish({"start": "3001", "time": "3010"})
    assert fin["resources"]["min_available_mb"] == 40 and fin["resources"]["max_swap_used_mb"] == 100
    assert logf.read_text().count("\n") == 4          # header + 3 samples


def test_snapshot_start_counts_and_estimate():
    from windhazard.storage import count_snapshots
    assert count_snapshots(0, 3000, 20) == 151                 # 20..3000 + the start time
    assert count_snapshots(0, 3000, 20, start=2001) == 50      # 2020..3000 only
    assert count_snapshots(0, 1500, 20, start=2001) == 0       # run ended before the window
    assert count_snapshots(3000, 4000, 50) == 21               # restart: 3050..4000 + 3000
    assert count_snapshots(0, 3000, 20, start=0) == 150        # start set: no extra start sample
    assert count_snapshots(0, 3000, None) == 0
    kw = dict(n_cells=2_588_895, n_procs=4, write_format="binary", n_iterations=3000, write_interval=500,
              keep_latest=2, n_keep=0, plane_points=95_626, n_probe_points=150, n_probe_scalars=7,
              retrieve_fields=True, plane_snapshot_interval=20)
    full = estimate_run_disk(**kw)
    win = estimate_run_disk(plane_snapshot_start=2001, **kw)
    assert win["plane_snapshots"] == 50
    assert abs((full["host_bytes"] - win["host_bytes"]) - 101 * 95_626 * 110.0) < 1


def test_snapshot_window_completeness():
    from windhazard.pipeline import snapshot_window
    full = [float(t) for t in range(2020, 3001, 20)]
    w = snapshot_window(full, 2001, 3000, 20, 2001)
    assert w["complete"] and w["n_expected"] == 50 and w["n_found"] == 50
    w = snapshot_window(full[:10], 2001, 3000, 20, 2001)          # run stopped at 2200
    assert not w["complete"] and w["n_found"] == 10 and w["missing"][0] == 2220


def test_snapshot_function_start_time():
    from windhazard.cfd.case_builder import _snapshot_function
    from windhazard.cfd.runner import FoamInstall
    foam = FoamInstall("foundation", "13", "x")
    assert "startTime" not in _snapshot_function(foam, 20, "1.5")
    txt = _snapshot_function(foam, 20, "1.5", 2001)
    assert "startTime           2001;" in txt and "executeAtStart      no;" in txt and "writeInterval       20;" in txt


def test_removed_pedestrian_refinement_is_refused():
    import pytest as _pt
    from windhazard.config import ConfigError, load_config
    import yaml, tempfile, pathlib
    base = pathlib.Path(__file__).resolve().parents[1] / "config" / "minimal_box.yaml"
    with tempfile.TemporaryDirectory() as d:
        p = pathlib.Path(d) / "old.yaml"
        p.write_text(yaml.safe_dump({"extends": str(base), "mesh": {"pedestrian_refinement": {"height": 3, "level": 2}}}))
        with _pt.raises((ConfigError, ValueError), match="pedestrian_refinement was removed"):
            load_config(p)


def test_label_suffix_validation():
    import pytest as _pt
    from windhazard.config import OutputConfig
    assert OutputConfig(output_formats=["PNG"], label_suffix="z0_0p01").label_suffix == "z0_0p01"
    with _pt.raises(ValueError):
        OutputConfig(output_formats=["PNG"], label_suffix="../x")


def test_outputs_of_another_configuration_are_not_overwritten(tmp_path):
    import json as _json

    import pytest as _pt
    from windhazard.pipeline import PipelineError, _refuse_foreign_outputs
    rc = tmp_path / "R_270W_report.json"
    _refuse_foreign_outputs(rc, "abc", tmp_path)                 # nothing there yet
    rc.write_text(_json.dumps({"config_hash": "abc"}))
    _refuse_foreign_outputs(rc, "abc", tmp_path)                 # same configuration: rerun allowed
    with _pt.raises(PipelineError, match="label_suffix"):
        _refuse_foreign_outputs(rc, "xyz", tmp_path)
