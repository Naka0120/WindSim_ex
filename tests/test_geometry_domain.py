import math
from pathlib import Path

import numpy as np
import pytest
import trimesh
from shapely.geometry import box

from windhazard.cfd.abl import local_to_cfd_angle
from windhazard.cfd.domain import DomainError, build_domain, solve_grading
from windhazard.config import load_config
from windhazard.geometry import build_site, validate_site
from windhazard.geometry.model import Building, SiteModel

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def cfg():
    return load_config(ROOT / "config" / "minimal_box.yaml")


def test_box_building_is_valid_solid(cfg):
    site = build_site(cfg.geometry)
    rep = validate_site(site, 400)
    assert rep.ok, rep.to_dict()
    b = site.buildings[0]
    assert b.mesh.is_watertight and b.mesh.volume > 0
    assert b.mesh.bounds[1][2] == pytest.approx(20.0)
    assert b.footprint.area == pytest.approx(400.0)


def test_validation_detects_open_mesh_and_inverted_normals():
    m = trimesh.creation.box(extents=(10, 10, 10))
    open_mesh = trimesh.Trimesh(m.vertices, m.faces[:-2], process=False)
    inverted = m.copy()
    inverted.invert()
    site = SiteModel([
        Building("open", open_mesh, box(-5, -5, 5, 5), 10, "test"),
        Building("inv", inverted, box(20, 20, 30, 30), 10, "test"),
        Building("tall", m, box(50, 50, 60, 60), 900, "test"),
    ])
    rep = validate_site(site, 400)
    checks = {(i.building, i.check) for i in rep.issues if i.severity == "error"}
    assert ("open", "watertight") in checks
    assert ("inv", "normals") in checks
    assert ("tall", "height") in checks
    assert not rep.ok


def test_validation_detects_duplicate_buildings():
    m = trimesh.creation.box(extents=(10, 10, 10))
    fp = box(-5, -5, 5, 5)
    rep = validate_site(SiteModel([Building("a", m, fp, 10, "x"), Building("b", m, fp, 10, "y")]), 400)
    assert any(i.check == "overlap" and i.severity == "error" for i in rep.issues)


def test_solve_grading():
    r = solve_grading(0.6, 30, 120.0)
    assert 0.6 * (r**30 - 1) / (r - 1) == pytest.approx(120.0, rel=1e-9)
    assert solve_grading(5.0, 30, 120.0) == 1.0


def test_domain_west_wind(cfg):
    site = build_site(cfg.geometry)
    dom = build_domain(cfg, site, local_to_cfd_angle(270))
    H = 20.0
    assert dom.xmin <= -10 - 5 * H and dom.xmax >= 10 + 15 * H
    assert dom.ymin <= -10 - 5 * H and dom.ymax >= 10 + 5 * H
    assert dom.zmax == pytest.approx(H + 5 * H)
    assert (dom.xmax - dom.xmin) / dom.nx == pytest.approx(cfg.mesh.base_cell_size)
    zf = dom.z_faces()
    assert zf[1] - zf[0] == pytest.approx(0.6, rel=1e-3) and zf[-1] == pytest.approx(dom.zmax)
    assert dom.blockage_ratio < 0.03
    assert dom.min_ground_cell_center() > cfg.wind.roughness_length
    x, y, z = dom.inside_point
    assert dom.xmin < x < dom.xmax and dom.ymin < y < dom.ymax and dom.zmin < z < dom.zmax


def test_domain_north_wind_rotates_geometry(cfg):
    cfg.geometry.buildings[0].size = (40.0, 10.0, 20.0)  # long in x (east-west)
    site = build_site(cfg.geometry)
    dom = build_domain(cfg, site, local_to_cfd_angle(0))
    (x0, y0, _), (x1, y1, _) = dom.buildings_cfd.bounds
    # flow is along -y in the local frame -> the building's long side faces the flow (spans y in CFD frame)
    assert (y1 - y0) == pytest.approx(40.0) and (x1 - x0) == pytest.approx(10.0)
    assert math.degrees(dom.phi) == pytest.approx(90.0)


def test_cell_limit_enforced(cfg):
    cfg.mesh.max_cells = 1000
    with pytest.raises(DomainError, match="max_cells"):
        build_domain(cfg, build_site(cfg.geometry), 0.0)
