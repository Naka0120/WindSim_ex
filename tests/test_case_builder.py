from pathlib import Path

import pytest

from windhazard.cfd.abl import local_to_cfd_angle
from windhazard.cfd.case_builder import CaseBuildError, FoamInstall, build_case, render
from windhazard.cfd.domain import build_domain
from windhazard.config import load_config
from windhazard.geometry import build_site
from windhazard.pipeline import make_abl

ROOT = Path(__file__).resolve().parents[1]


def _build(tmp_path, flavor, version):
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    site = build_site(cfg.geometry)
    dom = build_domain(cfg, site, local_to_cfd_angle(270))
    foam = FoamInstall(flavor, version, "/x/etc/bashrc")
    meta = build_case(tmp_path / "case", cfg, dom, foam, make_abl(cfg))
    return tmp_path / "case", meta


def test_render_rejects_missing_values():
    with pytest.raises(CaseBuildError):
        render("a {{missing}} b", {})


def test_foundation_case(tmp_path):
    case, meta = _build(tmp_path, "foundation", "13")
    assert (case / "constant/geometry/buildings.stl").exists()
    assert (case / "constant/momentumTransport").exists()
    assert (case / "constant/physicalProperties").exists()
    ctrl = (case / "system/controlDict").read_text()
    assert "application     foamRun;" in ctrl and "incompressibleFluid" in ctrl
    u = (case / "0/U").read_text()
    assert "atmBoundaryLayerInletVelocity" in u and "zGround" in u and "flowDir         (1 0 0);" in u
    snappy = (case / "system/snappyHexMeshDict").read_text()
    assert "insidePoint" in snappy and "type triSurface;" in snappy and "type box;" in snappy
    assert "libatmosphericModels.so" in ctrl and "type        cutPlane;" in ctrl
    assert "nutkAtmRoughWallFunction" in (case / "0/nut").read_text()
    for p in case.rglob("*"):
        if p.is_file() and p.suffix != ".stl":
            assert "{{" not in p.read_text(), p
    assert meta["eval_z"] == 1.5
    assert meta["probe_order"].count("monitor") == 3


def test_esi_case(tmp_path):
    case, _ = _build(tmp_path, "esi", "v2406")
    assert (case / "constant/triSurface/buildings.stl").exists()
    assert (case / "constant/turbulenceProperties").exists()
    assert "application     simpleFoam;" in (case / "system/controlDict").read_text()
    u = (case / "0/U").read_text()
    assert "d               uniform 0;" in u and "zGround" not in u
    assert "locationInMesh" in (case / "system/snappyHexMeshDict").read_text()


def test_old_foundation_rejected(tmp_path):
    with pytest.raises(CaseBuildError):
        _build(tmp_path, "foundation", "9")


def test_averaging_writes_two_phase_controldicts(tmp_path):
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    cfg.solver.averaging.enabled = True   # optional fallback, off in minimal_box since 2026-11-25
    cfg.solver.averaging.spinup_iterations = 1000
    cfg.solver.averaging.average_iterations = 5000
    site = build_site(cfg.geometry)
    dom = build_domain(cfg, site, local_to_cfd_angle(270))
    case = tmp_path / "case"
    build_case(case, cfg, dom, FoamInstall("foundation", "13", "/x"), make_abl(cfg))
    c1 = (case / "system/controlDict").read_text()
    c2 = (case / "system/controlDict.averaging").read_text()
    av = cfg.solver.averaging
    assert f"endTime         {av.spinup_iterations};" in c1 and "fieldAverage" not in c1
    assert f"endTime         {av.spinup_iterations + av.average_iterations};" in c2
    assert "type            fieldAverage;" in c2 and "prime2Mean      yes;" in c2
    assert "(U k UMean UPrime2Mean)" in c2 and "(U k)" in c1


def test_top_boundary_and_sigma_eps(tmp_path):
    cfg = load_config(ROOT / "config" / "minimal_empty_both.yaml")
    site = build_site(cfg.geometry)
    dom = build_domain(cfg, site, local_to_cfd_angle(270))
    case = tmp_path / "case"
    build_case(case, cfg, dom, FoamInstall("foundation", "13", "/x"), make_abl(cfg))
    u = (case / "0/U").read_text()
    top = u[u.index("    top\n"):u.index("    ground")]
    assert "atmBoundaryLayerInletVelocity" in top
    assert "atmBoundaryLayerInletEpsilon" in (case / "0/epsilon").read_text().split("    top\n")[1]
    mt = (case / "constant/momentumTransport").read_text()
    assert "kEpsilonCoeffs" in mt and "sigmaEps        1.1674;" in mt
    assert not (case / "system/snappyHexMeshDict").exists()      # empty domain: blockMesh only
    assert not (case / "constant/geometry").exists()
    # default config keeps slip top and default coefficients
    cfg0 = load_config(ROOT / "config" / "minimal_empty.yaml")
    case0 = tmp_path / "case0"
    build_case(case0, cfg0, build_domain(cfg0, site, 0.0), FoamInstall("foundation", "13", "/x"), make_abl(cfg0))
    assert "kEpsilonCoeffs" not in (case0 / "constant/momentumTransport").read_text()
    u0 = (case0 / "0/U").read_text()
    assert "slip" in u0[u0.index("    top\n"):u0.index("    ground")]


def test_atm_rough_epsilon_wall_function(tmp_path):
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    cfg.turbulence.epsilon_wall_function = "atm_rough"
    site = build_site(cfg.geometry)
    dom = build_domain(cfg, site, local_to_cfd_angle(270))
    case = tmp_path / "case"
    build_case(case, cfg, dom, FoamInstall("foundation", "13", "/x"), make_abl(cfg))
    eps = (case / "0/epsilon").read_text()
    assert "ground          { type epsilonAtmRoughWallFunction; z0 uniform 0.05;" in eps
    assert "buildings       { type epsilonAtmRoughWallFunction; z0 uniform 0;" in eps
    assert "epsilonWallFunction;" not in eps          # no mixing of wall-cell types
    assert '"libwindhazardWallFunctions.so"' in (case / "system/controlDict").read_text()
    with pytest.raises(CaseBuildError):
        build_case(tmp_path / "esi", cfg, dom, FoamInstall("esi", "v2406", "/x"), make_abl(cfg))


def test_library_source_hash_ignores_build_products(tmp_path):
    from windhazard.cfd.case_builder import USER_LIBRARY_SRC
    from windhazard.cfd.runner import source_hash
    import shutil
    src = tmp_path / "lib"
    shutil.copytree(USER_LIBRARY_SRC, src)
    h0 = source_hash(src)
    (src / "lnInclude").mkdir(exist_ok=True)
    (src / "lnInclude" / "x.H").write_text("x")
    (src / "Make" / "linuxArm64").mkdir(parents=True, exist_ok=True)
    (src / "Make" / "linuxArm64" / "a.o").write_text("o")
    assert source_hash(src) == h0
    c = next(src.rglob("*.C"))
    c.write_text(c.read_text() + "\n// change\n")
    assert source_hash(src) != h0


def test_nut_max_coeff(tmp_path):
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    site = build_site(cfg.geometry)
    dom = build_domain(cfg, site, local_to_cfd_angle(270))
    case = tmp_path / "case"
    build_case(case, cfg, dom, FoamInstall("foundation", "13", "/x"), make_abl(cfg))
    assert "nutMaxCoeff     1e+08;" in (case / "constant/momentumTransport").read_text()
    cfg.turbulence.nut_max_coeff = 1e5   # OpenFOAM default: clips the ABL nut
    with pytest.raises(CaseBuildError, match="nut_max_coeff"):
        build_case(tmp_path / "c2", cfg, dom, FoamInstall("foundation", "13", "/x"), make_abl(cfg))
