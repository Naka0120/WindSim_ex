"""Generate an OpenFOAM case directory from the common internal model.

Templates live in ``openfoam/templates/{common,foundation,esi}``; a flavour
file overrides a common file at the same relative path. Placeholders use
``{{name}}`` (OpenFOAM itself uses ``$name``). Any unknown or leftover
placeholder is an error.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from ..config import Config
from .abl import ABLProfile
from .domain import Domain

if TYPE_CHECKING:
    from .monitoring import MonitorPlan

TEMPLATE_ROOT = Path(__file__).resolve().parents[3] / "openfoam" / "templates"
USER_LIBRARY_SRC = Path(__file__).resolve().parents[3] / "openfoam" / "src" / "windhazardWallFunctions"
USER_LIBRARY = "libwindhazardWallFunctions"
_PLACEHOLDER = re.compile(r"\{\{(\w+)\}\}")


class CaseBuildError(RuntimeError):
    pass


@dataclass(frozen=True)
class FoamInstall:
    """Detected OpenFOAM distribution (see runner.detect_openfoam)."""

    flavor: str        # "foundation" (openfoam.org) | "esi" (openfoam.com)
    version: str       # e.g. "13" or "v2406"
    bashrc: str

    @property
    def major(self) -> int:
        m = re.search(r"\d+", self.version)
        return int(m.group()) if m else 0

    def validate(self) -> None:
        if self.flavor == "foundation" and self.major < 11:
            raise CaseBuildError(
                f"OpenFOAM Foundation v{self.version} is not supported (templates target v11+)"
            )
        if self.flavor == "esi" and self.major < 2006:
            raise CaseBuildError(f"OpenFOAM {self.version} is not supported (need v2006+)")
        if self.flavor not in ("foundation", "esi"):
            raise CaseBuildError(f"unknown OpenFOAM flavour {self.flavor}")

    @property
    def geometry_dir(self) -> str:
        return "constant/geometry" if self.flavor == "foundation" else "constant/triSurface"

    @property
    def inside_point_keyword(self) -> str:
        return "insidePoint" if self.flavor == "foundation" and self.major >= 12 else "locationInMesh"

    @property
    def solver_command(self) -> str:
        return "foamRun" if self.flavor == "foundation" else "simpleFoam"


def render(template: str, values: dict[str, object]) -> str:
    def sub(m: re.Match[str]) -> str:
        key = m.group(1)
        if key not in values:
            raise CaseBuildError(f"template placeholder '{key}' has no value")
        return str(values[key])

    return _PLACEHOLDER.sub(sub, template)


def _fmt(x: float) -> str:
    return f"{x:.6g}"


def _vec(v: tuple[float, ...] | list[float]) -> str:
    return "(" + " ".join(_fmt(c) for c in v) + ")"


def probe_points(dom: Domain, eval_z: float) -> dict[str, list[tuple[float, float, float]]]:
    """Monitoring points in the CFD frame.

    - inlet column / downstream lateral column: ABL horizontal homogeneity check
    - monitors near the building: convergence of pedestrian-level speed
    """
    dx = (dom.xmax - dom.xmin) / dom.nx
    heights = [h for h in (1.5, 3.0, 5.0, 10.0, 20.0, 40.0, 80.0) if h < dom.zmax - dom.zmin]
    if len(dom.buildings_cfd.faces):
        (bx0, by0, _), (bx1, by1, _) = dom.buildings_cfd.bounds
    else:  # empty domain: monitors around the origin
        bx0 = by0 = bx1 = by1 = 0.0
    z0 = dom.zmin
    xin = dom.xmin + 2.5 * dx
    xfar, yfar = dom.xmax - 2.5 * dx, dom.ymax - 2.5 * dx
    H = dom.H
    out = {
        "inlet": [(xin, 0.0, z0 + h) for h in heights],
        "far": [(xfar, yfar, z0 + h) for h in heights],
        "monitor": [
            (bx1 + 1.0 * H, 0.5 * (by0 + by1), z0 + eval_z),        # wake
            (0.5 * (bx0 + bx1), by1 + 0.25 * H, z0 + eval_z),       # side / corner stream
            (bx0 - 0.5 * H, 0.5 * (by0 + by1), z0 + eval_z),        # upstream stagnation region
        ],
    }
    if not len(dom.buildings_cfd.faces):
        # empty domain (ABL check): also a column at the model origin, i.e. in the refined
        # evaluation area, where the ground cells are the finest
        out["centre"] = [(0.0, 0.0, z0 + h) for h in heights]
    return out


AVERAGE_FUNCTION = """    fieldAverage
    {
        type            fieldAverage;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
        mean            yes;
        prime2Mean      yes;
        fields          (U);
    }"""


MONITOR_FUNCTION = """    // automatic monitor points (cfd/monitoring.py), every iteration; recording only
    monitors
    {{
        type            probes;
        libs            ("libsampling.so");
        writeControl    timeStep;
        writeInterval   1;
        fields          ({fields});
        #include        "monitorLocations"
    }}"""


def _snapshot_function(foam: "FoamInstall", interval: int, eval_z: str, start: int | None = None) -> str:
    """Evaluation-plane snapshots every ``interval`` iterations (storage.plane_snapshot_interval),
    written to postProcessing/sample_snapshots; sample_eval (final result) is unchanged.
    ``start`` (storage.plane_snapshot_start): no snapshot before this iteration (functionObject
    startTime; Foundation and ESI)."""
    if foam.flavor == "foundation":
        plane = (f"                type        cutPlane;\n                planeType   pointAndNormal;\n"
                 f"                point       (0 0 {eval_z});\n                normal      (0 0 1);\n")
    else:
        plane = ("                type        cuttingPlane;\n                planeType   pointAndNormal;\n"
                 f"                pointAndNormalDict\n                {{\n                    point   (0 0 {eval_z});\n"
                 "                    normal  (0 0 1);\n                }\n")
    return ("    sample_snapshots\n    {\n        type                surfaces;\n"
            '        libs                ("libsampling.so");\n        writeControl        timeStep;\n'
            f"        writeInterval       {interval};\n"
            + (f"        startTime           {start};\n        executeAtStart      no;\n" if start is not None else "")
            + "        surfaceFormat       raw;\n"
            "        interpolationScheme cellPoint;\n        fields              (U k);\n"
            "        surfaces\n        {\n            evalPlane\n            {\n" + plane +
            "                interpolate true;\n            }\n        }\n    }")


def purge_write(cfg: Config) -> int:
    """purgeWrite: with storage.keep_iterations the solver must not purge (the storage guard
    removes only writes that are neither latest nor kept); otherwise keep_latest."""
    return 0 if cfg.storage.keep_iterations else cfg.storage.keep_latest


def _phase_values(cfg: Config, averaging_phase: bool) -> dict[str, object]:
    """controlDict values. Without averaging: one run to max_iterations.
    With averaging: phase 1 (spin-up, writes at its end) and phase 2 (restart
    with fieldAverage until spin-up + average iterations)."""
    av = cfg.solver.averaging
    if not av.enabled:
        return {"end_time": cfg.solver.max_iterations, "write_interval": cfg.solver.write_interval,
                "average_function": "", "sample_fields": "(U k)"}
    if not averaging_phase:
        return {"end_time": av.spinup_iterations, "write_interval": av.spinup_iterations,
                "average_function": "", "sample_fields": "(U k)"}
    return {"end_time": av.spinup_iterations + av.average_iterations,
            "write_interval": av.average_iterations,
            "average_function": AVERAGE_FUNCTION, "sample_fields": "(U k UMean UPrime2Mean)"}


def case_values(cfg: Config, dom: Domain, foam: FoamInstall, abl: ABLProfile, ground_z: float,
                monitors_cfd: list[tuple[float, float, float]] | None = None) -> dict[str, object]:
    # Both flavours compute u* = kappa*Uref/ln((Zref + z0)/z0), i.e. Zref is measured
    # from the displaced ground (zGround or d). Our ABLProfile uses Zref above the
    # terrain, so the value passed to OpenFOAM is Zref - d.
    common_abl = [
        "flowDir         (1 0 0);",
        "zDir            (0 0 1);",
        f"Uref            {_fmt(abl.u_ref)};",
        f"Zref            {_fmt(abl.z_ref - abl.d)};",
        f"z0              uniform {_fmt(abl.z0)};",
        f"kappa           {_fmt(abl.kappa)};",
        f"Cmu             {_fmt(abl.cmu)};",
    ]
    if foam.flavor == "foundation":
        # Foundation: U = u*/kappa ln((z - zGround + z0)/z0); d is applied by shifting zGround.
        common_abl.append(f"zGround         uniform {_fmt(ground_z + abl.d)};")
    else:
        # ESI (v2006+): U = u*/kappa ln((z - d + z0)/z0), z absolute
        common_abl.append(f"d               uniform {_fmt(ground_z + abl.d)};")
    abl_entries = "\n        ".join(common_abl)

    if cfg.domain.top_boundary == "abl_fixed":
        def top(bc: str) -> str:
            return f"type            {bc};\n        {abl_entries}\n        value           $internalField;"
        top_U = top("atmBoundaryLayerInletVelocity")
        top_k = top("atmBoundaryLayerInletK")
        top_eps = top("atmBoundaryLayerInletEpsilon")
    else:
        top_U = top_k = top_eps = "type            slip;"
    if cfg.turbulence.epsilon_wall_function == "atm_rough":
        if foam.flavor != "foundation":
            raise CaseBuildError("epsilonAtmRoughWallFunction is only built for OpenFOAM Foundation")
        # every wall patch must use the same wall-cell wall function type
        eps_ground = (f"type epsilonAtmRoughWallFunction; z0 uniform {_fmt(abl.z0)}; "
                      "value $internalField;")
        eps_buildings = "type epsilonAtmRoughWallFunction; z0 uniform 0; value $internalField;"
        extra_libs = f' "{USER_LIBRARY}.so"'
    else:
        eps_ground = eps_buildings = "type epsilonWallFunction; value $internalField;"
        extra_libs = ""
    # nut limiter (Foundation): the ABL needs nut up to kappa u* (ztop - d + z0)
    nut_needed = abl.kappa * abl.u_star * (dom.zmax - dom.zmin - abl.d + abl.z0)
    nut_limit = cfg.turbulence.nut_max_coeff * cfg.atmosphere.kinematic_viscosity
    if foam.flavor == "foundation" and nut_limit < 2 * nut_needed:
        raise CaseBuildError(
            f"turbulence.nut_max_coeff={cfg.turbulence.nut_max_coeff:g} limits nut to {nut_limit:.3g} m2/s, "
            f"but the ABL needs up to {nut_needed:.3g} m2/s at the domain top (factor 2 margin required)")
    nut_max = f"\n    nutMaxCoeff     {cfg.turbulence.nut_max_coeff:g};" if foam.flavor == "foundation" else ""
    sig = cfg.turbulence.sigma_epsilon_value()
    ras_coeffs = nut_max + ("" if sig is None else (
        "\n    kEpsilonCoeffs\n    {\n"
        f"        Cmu             {_fmt(cfg.turbulence.Cmu)};\n"
        f"        C1              {_fmt(cfg.turbulence.C1)};\n"
        f"        C2              {_fmt(cfg.turbulence.C2)};\n"
        f"        sigmaEps        {sig:.4f};\n    }}"))

    conv = cfg.solver.convergence.residuals
    fac = cfg.solver.residual_control_factor
    residual_control = "" if fac is None else (
        "residualControl\n    {\n"
        f"        p               {conv['p'] * fac:g};\n"
        f"        U               {conv['U'] * fac:g};\n"
        f"        k               {conv['k'] * fac:g};\n"
        f"        epsilon         {conv['epsilon'] * fac:g};\n"
        "    }"
    )
    algorithm = (
        "SIMPLE\n{\n    nNonOrthogonalCorrectors 0;\n    consistent      no;\n    "
        + residual_control + "\n}"
    )
    if foam.flavor == "foundation":
        app = "application     foamRun;\nsolver          incompressibleFluid;"
    else:
        app = "application     simpleFoam;"

    # snappyHexMesh geometry syntax: Foundation v12+ uses triSurface/file and box
    # (checked against $FOAM_TUTORIALS/incompressibleFluid/windAroundBuildings, v13);
    # ESI uses triSurfaceMesh/searchableBox with levels ((distance level)).
    foundation = foam.flavor == "foundation"
    has_buildings = bool(len(dom.buildings_cfd.faces))
    if foundation:
        building_geo = '    buildings\n    {\n        type triSurface;\n        file "buildings.stl";\n    }'
    else:
        building_geo = "    buildings.stl\n    {\n        type triSurfaceMesh;\n        name buildings;\n    }"
    boxes_geo, boxes_reg = [], []
    for b in dom.refinement_boxes:
        box_type = "box" if foundation else "searchableBox"
        boxes_geo.append(
            f"    {b.name}\n    {{\n        type {box_type};\n"
            f"        min {_vec(b.min)};\n        max {_vec(b.max)};\n    }}"
        )
        lvl = f"level {b.level};" if foundation else f"levels ((1e15 {b.level}));"
        boxes_reg.append(f"        {b.name} {{ mode inside; {lvl} }}")

    for name, level, _ in dom.narrow_regions_cfd:   # narrow gaps / notches (closed volumes)
        boxes_geo.append(f'    {name}\n    {{\n        type triSurface;\n        file "{name}.stl";\n    }}' if foundation
                         else f"    {name}.stl\n    {{\n        type triSurfaceMesh;\n        name {name};\n    }}")
        lvl = f"level {level};" if foundation else f"levels ((1e15 {level}));"
        boxes_reg.append(f"        {name} {{ mode inside; {lvl} }}")

    eval_z = ground_z + cfg.output.evaluation_height
    pts = probe_points(dom, cfg.output.evaluation_height)
    all_pts = pts["inlet"] + pts["far"] + pts["monitor"] + pts.get("centre", [])

    return {
        "generator_note": f"{foam.flavor} {foam.version}",
        "U_init": _vec((abl.u_ref, 0.0, 0.0)),
        "k_init": _fmt(abl.k),
        "epsilon_init": _fmt(float(abl.epsilon(abl.z_ref))),
        "abl_entries": abl_entries,
        "top_U": top_U, "top_k": top_k, "top_epsilon": top_eps,
        "eps_ground": eps_ground, "eps_buildings": eps_buildings, "extra_libs": extra_libs,
        "ras_coeffs": ras_coeffs,
        "z0": _fmt(abl.z0),
        "nu": _fmt(cfg.atmosphere.kinematic_viscosity),
        "xmin": _fmt(dom.xmin), "xmax": _fmt(dom.xmax),
        "ymin": _fmt(dom.ymin), "ymax": _fmt(dom.ymax),
        "zmin": _fmt(dom.zmin), "zmax": _fmt(dom.zmax),
        "nx": dom.nx, "ny": dom.ny, "nz": dom.nz,
        "z_grading": _fmt(dom.expansion_ratio),
        # empty site (ABL check): no surface, castellation by the refinement regions only
        "building_geometry": building_geo if has_buildings else "",
        "refinement_surfaces": (
            "        buildings\n        {\n"
            f"            level ({dom.building_level[0]} {dom.building_level[1]});\n"
            "            patchInfo { type wall; }\n        }") if has_buildings else "",
        "snap": "true" if has_buildings else "false",
        "refinement_box_geometry": "\n".join(boxes_geo),
        "refinement_box_regions": "\n".join(boxes_reg),
        "max_cells": max(cfg.mesh.max_cells * 2, 2_000_000),
        "n_cells_between_levels": cfg.mesh.n_cells_between_levels,
        "max_skewness": _fmt(cfg.mesh.max_skewness),
        "building_level_min": dom.building_level[0],
        "building_level_max": dom.building_level[1],
        "inside_point_keyword": foam.inside_point_keyword,
        "inside_x": _fmt(dom.inside_point[0]),
        "inside_y": _fmt(dom.inside_point[1]),
        "inside_z": _fmt(dom.inside_point[2]),
        "algorithm_dicts": algorithm,
        **{f"relax_{k}": _fmt(v) for k, v in cfg.solver.relaxation.items()},
        "n_procs": cfg.openfoam.n_procs,
        "application_entries": app,
        **_phase_values(cfg, averaging_phase=False),
        "write_format": cfg.openfoam.write_format,
        "probe_points": "\n".join(f"            {_vec(p)}" for p in all_pts),
        "eval_z": _fmt(eval_z),
        "purge_write": purge_write(cfg),
        "monitor_function": MONITOR_FUNCTION.format(fields=" ".join(cfg.monitoring.fields)) if monitors_cfd else "",
        "snapshot_function": _snapshot_function(foam, cfg.storage.plane_snapshot_interval, _fmt(eval_z),
                                                cfg.storage.plane_snapshot_start)
        if cfg.storage.plane_snapshot_interval else "",
        "_probe_groups": pts,
    }


def _monitors_in_domain(plan: "MonitorPlan | None", dom: Domain, phi: float, ground_z: float
                        ) -> tuple[list[dict[str, object]], list[tuple[float, float, float]], int]:
    """Monitor points inside the CFD domain box: (records, CFD coordinates, n dropped)."""
    from .monitoring import to_cfd

    if plan is None or not plan.points:
        return [], [], 0
    recs, pts, dropped = [], [], 0
    for p, c in zip(plan.points, to_cfd(plan.points, phi, ground_z)):
        if dom.xmin < c[0] < dom.xmax and dom.ymin < c[1] < dom.ymax and dom.zmin < c[2] < dom.zmax:
            recs.append({**p.__dict__, "cfd": [float(v) for v in c]})
            pts.append(c)
        else:
            dropped += 1
    return recs, pts, dropped


def build_case(case_dir: Path, cfg: Config, dom: Domain, foam: FoamInstall, abl: ABLProfile,
               ground_z: float = 0.0, monitors: "MonitorPlan | None" = None, phi: float = 0.0,
               end_time: int | None = None) -> dict[str, object]:
    """``end_time`` overrides solver.max_iterations as the controlDict endTime (restart of a
    saved run to a later iteration; not with iteration averaging)."""
    from .monitoring import probe_locations_text

    foam.validate()
    mon_recs, mon_pts, mon_dropped = _monitors_in_domain(monitors, dom, phi, ground_z)
    values = case_values(cfg, dom, foam, abl, ground_z, mon_pts)
    if end_time is not None:
        if cfg.solver.averaging.enabled:
            raise CaseBuildError("end_time override (restart) is not supported with solver.averaging")
        values["end_time"] = int(end_time)
    probe_groups = values.pop("_probe_groups")
    files: dict[str, str] = {}
    for layer in ("common", foam.flavor):
        root = TEMPLATE_ROOT / layer
        for p in sorted(root.rglob("*")):
            if p.is_file():
                files[str(p.relative_to(root))] = p.read_text()
    case_dir.mkdir(parents=True, exist_ok=True)
    for rel, text in files.items():
        out = render(text, values)
        if "{{" in out:
            raise CaseBuildError(f"unrendered placeholder left in {rel}")
        dest = case_dir / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(out)
        if rel == "system/controlDict" and cfg.solver.averaging.enabled:
            out2 = render(text, {**values, **_phase_values(cfg, averaging_phase=True)})
            (case_dir / "system" / "controlDict.averaging").write_text(out2)
    if mon_pts:
        (case_dir / "system" / "monitorLocations").write_text(probe_locations_text(mon_pts))
    if len(dom.buildings_cfd.faces):
        geo = case_dir / foam.geometry_dir
        geo.mkdir(parents=True, exist_ok=True)
        dom.buildings_cfd.export(geo / "buildings.stl", file_type="stl_ascii")
        for name, _, mesh in dom.narrow_regions_cfd:
            mesh.export(geo / f"{name}.stl", file_type="stl_ascii")
    elif not dom.refinement_boxes:
        (case_dir / "system" / "snappyHexMeshDict").unlink()  # background mesh only
    meta = {
        "flavor": foam.flavor, "version": foam.version,
        "probe_groups": {k: [list(map(float, p)) for p in v] for k, v in probe_groups.items()},
        "probe_order": [g for g in ("inlet", "far", "monitor", "centre") for _ in probe_groups.get(g, [])],
        "eval_z": float(np.round(ground_z + cfg.output.evaluation_height, 6)),
        "averaging": cfg.solver.averaging.model_dump(),
        "domain": dom.describe(),
        "abl": abl.summary(),
        "monitors": {"points": mon_recs, "dropped_outside_domain": mon_dropped,
                     "stats": monitors.stats if monitors else None,
                     "fluid_check": None, "use_for_convergence": False} if monitors is not None else None,
        "storage": {"purge_write": purge_write(cfg), **cfg.storage.model_dump(mode="json")},
    }
    (case_dir / "windhazard_case.json").write_text(json.dumps(meta, indent=2, default=float))
    return meta
