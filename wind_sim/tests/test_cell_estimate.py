"""A-priori cell estimate (cfd/cell_estimate.py) and the resource checks built on it."""
from pathlib import Path

import pytest
import trimesh
from shapely.geometry import box

from windhazard.cfd.abl import local_to_cfd_angle
from windhazard.cfd.cell_estimate import estimate
from windhazard.cfd.domain import Domain, build_domain
from windhazard.config import RefinementBox, load_config
from windhazard.geometry import build_site, validate_site
from windhazard.geometry.model import SiteModel
from windhazard.storage import GB, check_mesh_resources, estimate_mesh_resources

ROOT = Path(__file__).resolve().parents[1]


def _dom(boxes=(), footprints=(), prisms=(), building_level=(1, 1), nz=4, height=40.0) -> Domain:
    """10 x 10 background cells of 10 m, nz uniform layers."""
    return Domain(phi=0.0, H=10.0, xmin=0.0, xmax=100.0, ymin=0.0, ymax=100.0, zmin=0.0, zmax=height,
                  nx=10, ny=10, nz=nz, z_ratio=1.0, first_cell_height=height / nz,
                  buildings_cfd=trimesh.Trimesh(), refinement_boxes=list(boxes), building_level=building_level,
                  inside_point=(1.0, 1.0, 39.0), blockage_ratio=0.0, estimated_cells=0,
                  narrow_prisms_cfd=list(prisms), footprints_cfd=list(footprints))


def test_background_only_is_exact():
    e = estimate(_dom(), 3)
    assert e.cells == e.cells_before_removal == 400


def test_box_on_cell_boundaries_counts_refined_cells_once():
    b = RefinementBox(name="a", min=(20.0, 20.0, -1.0), max=(40.0, 40.0, 10.0), level=1)
    e = estimate(_dom([b]), 0)                       # no transition shells
    assert e.cells == 400 - 4 + 4 * 8                # 2 x 2 x 1 background cells split once
    # the same box twice, and a level-1 box inside it: nothing counted twice
    inner = RefinementBox(name="b", min=(20.0, 20.0, -1.0), max=(30.0, 30.0, 10.0), level=1)
    assert estimate(_dom([b, b, inner]), 0).cells == e.cells
    # a level-2 box nested in it replaces (not adds to) the level-1 cells of that column
    fine = RefinementBox(name="c", min=(20.0, 20.0, -1.0), max=(30.0, 30.0, 10.0), level=2)
    e2 = estimate(_dom([b, fine]), 0)
    assert e2.cells == 400 - 4 + 3 * 8 + 64
    assert e2.by_level == {0: 396, 1: 24, 2: 64}


def test_box_top_uses_the_cell_centre_rule():
    # top at 14 m: the layer 10-20 m has its centre (15 m) outside -> not refined at all
    below = RefinementBox(name="a", min=(20.0, 20.0, -1.0), max=(30.0, 30.0, 14.0), level=1)
    assert estimate(_dom([below]), 0).cells == 400 - 1 + 8
    # top at 16 m: centre inside -> the whole 10-20 m cell is split, too
    above = RefinementBox(name="a", min=(20.0, 20.0, -1.0), max=(30.0, 30.0, 16.0), level=1)
    assert estimate(_dom([above]), 0).cells == 400 - 2 + 16
    # level 2: of the 10-20 m layer only the half-cells with centres below 16 m go on to level 2
    two = RefinementBox(name="a", min=(20.0, 20.0, -1.0), max=(30.0, 30.0, 16.0), level=2)
    e = estimate(_dom([two]), 0)
    assert e.by_level[2] == 64 + 32                  # layer 0-10 fully, layer 10-20 lower half
    # horizontally: a box edge through a cell centre column is decided by the centre too
    edge = RefinementBox(name="a", min=(24.0, 20.0, -1.0), max=(40.0, 30.0, 10.0), level=1)
    assert estimate(_dom([edge]), 0).cells == 400 - 2 + 16          # centres 25 and 35 inside
    edge2 = RefinementBox(name="a", min=(26.0, 20.0, -1.0), max=(40.0, 30.0, 10.0), level=1)
    assert estimate(_dom([edge2]), 0).cells == 400 - 1 + 8          # centre 25 outside


def test_transition_shells_add_cells():
    b = RefinementBox(name="a", min=(40.0, 40.0, -1.0), max=(60.0, 60.0, 10.0), level=2)
    assert estimate(_dom([b]), 3).cells > estimate(_dom([b]), 0).cells


def test_cells_inside_buildings_are_removed():
    # a 20 m tall building over 2 x 2 background columns, no refinement (level 0)
    e = estimate(_dom(footprints=[(box(20.0, 20.0, 40.0, 40.0), 20.0)], building_level=(0, 0)), 0)
    assert e.cells_before_removal == 400
    assert e.cells == 400 - 2 * 2 * 2


def test_surface_band_and_estimate_below_naive_sum():
    fp = [(box(43.0, 43.0, 57.0, 57.0), 12.0)]
    e = estimate(_dom(footprints=fp, building_level=(2, 2)), 3)
    assert e.by_level.get(2, 0) > 0 and e.cells_before_removal > e.cells
    # a narrow-space prism at the surface level inside the band changes little (counted once)
    e2 = estimate(_dom(footprints=fp, prisms=[(2, box(57.0, 45.0, 60.0, 55.0), 12.0)], building_level=(2, 2)), 3)
    assert e.cells <= e2.cells < e.cells * 1.1


def test_build_domain_uses_upper_estimate():
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    dom = build_domain(cfg, build_site(cfg.geometry), local_to_cfd_angle(270))
    ce = dom.cell_estimate
    assert ce is not None and dom.cell_estimate_margin == cfg.mesh.cell_estimate_margin > 0
    assert dom.estimated_cells >= ce.cells * (1 + cfg.mesh.cell_estimate_margin)
    assert dom.cells_before_removal_upper >= ce.cells_before_removal >= ce.cells
    d = dom.describe()["cell_estimate"]
    assert d["cells_upper"] == dom.estimated_cells and d["margin"] == cfg.mesh.cell_estimate_margin
    # measured 300,570 cells (checkMesh, 2026-11-25): the upper estimate must not be below it
    assert dom.estimated_cells >= 300_570


def test_mesh_resource_check():
    est = estimate_mesh_resources(cells=2_000_000, cells_peak=3_300_000)   # snappy 4.3 GiB
    assert est["snappy_memory_bytes"] > est["solver_memory_bytes"] * 0.5
    mem = {"mem_total": 5 * GB, "mem_available": 4 * GB, "swap_total": 2 * GB, "swap_free": 2 * GB}
    stop, warn = check_mesh_resources(est, mem, 10 * GB, 2.0)
    assert stop == [] and any("snappyHexMesh" in w for w in warn)      # 4.3 GiB > 4 GiB available
    stop, _ = check_mesh_resources(est, {**mem, "swap_free": 0}, 10 * GB, 2.0)
    assert any("snappyHexMesh" in s for s in stop)
    stop, _ = check_mesh_resources(est, mem, int(2.1 * GB), 2.0)
    assert any(s.startswith("VM") for s in stop)


def test_validate_empty_site():
    rep = validate_site(SiteModel([]), 400)
    assert rep.ok


def test_min_ground_cell_centre_includes_narrow_spaces():
    d = _dom(building_level=(1, 1))                 # 10 m ground layer -> level 1: 5 m, centre 2.5 m
    assert d.min_ground_cell_center() == pytest.approx(2.5)
    d.narrow_prisms_cfd = [(3, box(10.0, 10.0, 12.0, 12.0), 5.0)]
    assert d.min_ground_cell_center() == pytest.approx(10.0 / 8 / 2)
