"""End-to-end pipeline: config -> geometry -> OpenFOAM case -> mesh -> solve -> map.

Stages (per wind direction): case, mesh, solve, post. Each stage records its
outcome in ``<case>/windhazard_report.json``; a stage failing its acceptance
check stops the pipeline (finishing a command is not treated as success).
"""

from __future__ import annotations

import json
import logging
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import shapely

from .cfd.abl import ABLProfile, direction_label, local_to_cfd_angle
from .cfd.case_builder import USER_LIBRARY, USER_LIBRARY_SRC, FoamInstall, build_case
from .cfd.checks import (abl_profile_check, assess_averaging, assess_convergence, load_probes,
                         parse_checkmesh, parse_solver_log)
from .cfd.domain import Domain, build_domain
from .cfd.monitoring import parse_probe_check, plan_monitor_points
from .cfd.runner import DIVERGED_CONTINUITY, FoamRunner, make_runner
from .config import Config, config_hash, resolve_auto
from .geometry import validate_site
from .geometry.loader import load_site
from .geometry.model import SiteModel
from .postprocessing.sample import (EvalGrid, latest_time_dir, read_raw_surface, speed_std_from_prime2mean,
                                    to_grid)
from .provenance import REPO_ROOT, environment, git_info
from .region.area import data_extent, evaluation_area
from .region.crs import LocalFrame
from .storage import (GB, RunStorageGuard, check_free_space, check_mesh_resources, estimate_mesh_resources,
                      estimate_run_disk, host_free_bytes, remote_free_bytes, remote_memory_bytes)
from .visualization.maps import write_csv, write_flag_png, write_geotiff, write_monitor_png, write_png

log = logging.getLogger(__name__)
STAGES = ("case", "mesh", "solve", "post")


class PipelineError(RuntimeError):
    pass


class RestartRefused(PipelineError):
    """A restart was refused before anything was created on the runner side."""


def _jsonable(o: object) -> object:
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    raise TypeError(type(o))


class Report:
    def __init__(self, path: Path) -> None:
        self.path = path
        self.data: dict[str, object] = json.loads(path.read_text()) if path.exists() else {}

    def set(self, key: str, value: object) -> None:
        self.data[key] = value
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.data, indent=2, ensure_ascii=False, default=_jsonable))


def make_abl(cfg: Config) -> ABLProfile:
    w, t = cfg.wind, cfg.turbulence
    assert isinstance(w.roughness_length, float) and isinstance(w.displacement_height, float)
    return ABLProfile(u_ref=w.reference_wind_speed, z_ref=w.reference_height, z0=w.roughness_length,
                      d=w.displacement_height, kappa=t.kappa, cmu=t.Cmu)


def prepare(cfg: Config, out_dir: Path) -> tuple[SiteModel, LocalFrame | None]:
    warnings = resolve_auto(cfg)
    for w in warnings:
        log.warning(w)
    try:
        frame: LocalFrame | None = LocalFrame.from_config(cfg)
    except Exception as exc:  # GeoTIFF/CSV geo-columns need it; checked in resolve_auto
        log.warning("no geographic frame: %s", exc)
        frame = None
    site, src_stats = load_site(cfg, frame)
    rep = validate_site(site, cfg.geometry.max_building_height)
    if src_stats:
        rep.stats["source"] = src_stats
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "geometry_quality.json").write_text(json.dumps(rep.to_dict(), indent=2, default=_jsonable))
    if not rep.ok:
        raise PipelineError(f"geometry validation failed; see {out_dir / 'geometry_quality.json'}")
    return site, frame


def case_dir_for(cfg: Config, direction: float) -> Path:
    name = cfg.target.region_name or "region"
    return REPO_ROOT / "cases" / f"{name}_{int(round(direction)):03d}deg_{config_hash(cfg)[:8]}"


def run_direction(cfg: Config, site: SiteModel, frame: LocalFrame | None, direction: float,
                  runner: FoamRunner, foam: FoamInstall, stages: tuple[str, ...],
                  case_dir: Path | None = None, restart: "Restart | None" = None,
                  mesh_from: "MeshSource | None" = None) -> dict[str, object]:
    case = case_dir or case_dir_for(cfg, direction)
    if restart is not None and "mesh" in stages:
        raise PipelineError("a restart reuses the source mesh: do not run the 'mesh' stage")
    if mesh_from is not None and restart is not None:
        raise PipelineError("--mesh-from (new run on an existing mesh) and --restart-from are exclusive")
    if mesh_from is not None and "mesh" not in stages:
        raise PipelineError("--mesh-from replaces the 'mesh' stage: include it in --stages")
    created_here = not case.exists()
    rep = Report(case / "windhazard_report.json")
    phi = local_to_cfd_angle(direction)
    abl = make_abl(cfg)
    ea = evaluation_area(cfg, frame)
    dom = build_domain(cfg, site, phi, ea, data_extent(cfg, ea) if frame is not None else None)
    abl_warn = abl.consistency_warnings(dom.min_ground_cell_center(), cfg.output.evaluation_height)
    for w in abl_warn + dom.warnings:
        log.warning(w)

    if "case" in stages:
        plan = None
        if cfg.monitoring.enabled:
            plan = plan_monitor_points(site, ea, direction, cfg.output.evaluation_height, cfg.monitoring,
                                       base_dir=REPO_ROOT)
            log.info("monitor points: %s", plan.stats)
        if (restart is not None or mesh_from is not None) and case.exists() and any(case.iterdir()):
            raise PipelineError(f"target {case} already exists; refusing to overwrite it")
        meta = build_case(case, cfg, dom, foam, abl, monitors=plan, phi=phi,
                          end_time=restart.end_time if restart else None)
        if plan is not None:
            write_monitor_png(case / "monitors.png", plan, site, ea, direction,
                              title=f"{cfg.target.region_name}: monitor points, wind from {direction:g}°")
        rep.set("config", cfg.model_dump(mode="json"))
        rep.set("config_hash", config_hash(cfg))
        rep.set("direction_deg", direction)
        rep.set("provenance", {"git": git_info(), "environment": environment(),
                               "openfoam": {"flavor": foam.flavor, "version": foam.version,
                                            "bashrc": foam.bashrc}})
        rep.set("frame", frame.describe() if frame else None)
        rep.set("domain", dom.describe())
        rep.set("abl", {**abl.summary(), "warnings": abl_warn})
        rep.set("case_meta", meta)
        rep.set("status", "case_built")
        if restart is not None:
            try:
                prepare_restart(cfg, case, runner, foam, rep, restart)
            except RestartRefused:
                if created_here:          # only what this call created; nothing exists remotely yet
                    import shutil

                    shutil.rmtree(case, ignore_errors=True)
                raise
            rep.set("status", "restart_prepared")

    if cfg.turbulence.epsilon_wall_function == "atm_rough" and ("mesh" in stages or "solve" in stages):
        # every OpenFOAM utility loads the controlDict libs, so build before meshing
        digest = runner.ensure_library(USER_LIBRARY_SRC)
        rep.set("user_library", {"name": USER_LIBRARY, "source": str(USER_LIBRARY_SRC.relative_to(REPO_ROOT)),
                                 "source_sha256": digest})

    if "mesh" in stages and mesh_from is not None:
        mesh_preflight(cfg, runner, dom, rep)
        try:
            prepare_mesh_copy(cfg, case, runner, rep, dom, mesh_from)
        except MeshCopyRefused:
            if created_here:          # refused before anything was pushed: remove what this call made
                import shutil

                shutil.rmtree(case, ignore_errors=True)
            raise
        rep.set("status", "meshed")
    elif "mesh" in stages:
        runner.push_case(case)
        mesh_preflight(cfg, runner, dom, rep)
        mesh_steps = [("blockMesh", "blockMesh")]
        # buildings, or an empty site with refinement regions (ABL check on the refined ground cells)
        if (case / "system" / "snappyHexMeshDict").exists():
            # Foundation v13: overwriting is the default and -overwrite is deprecated
            mesh_steps.append(("snappyHexMesh", "snappyHexMesh" if foam.flavor == "foundation"
                               else "snappyHexMesh -overwrite"))
        mesh_steps.append(("checkMesh", "checkMesh"))
        for name, cmd in mesh_steps:
            res = runner.run(case, name, cmd)
            if not res.ok:
                rep.set("status", f"failed:{name}")
                raise PipelineError(f"{name} failed; see {res.log_path}")
        mc = parse_checkmesh((case / "logs" / "log.checkMesh").read_text())
        rep.set("mesh_check", asdict(mc))
        if not mc.ok:
            rep.set("status", "failed:checkMesh_quality")
            raise PipelineError(f"checkMesh reported problems: {mc.flagged_lines}")
        rep.set("status", "meshed")

    if "solve" in stages:
        n = cfg.openfoam.n_procs
        solver = foam.solver_command
        solve_cmd = solver if n == 1 else f"mpirun -np {n} {solver} -parallel"
        rst = json.loads((case / "windhazard_case.json").read_text()).get("restart")
        # a restart continues from the inherited decomposed fields: no decomposition
        steps = [] if (n == 1 or rst) else [("decomposePar", "decomposePar -force")]
        steps.append(("solver", solve_cmd))
        if cfg.solver.averaging.enabled:
            # phase 2: switch to the averaging controlDict and restart from the spin-up result
            steps += [("switchToAveraging", "cp system/controlDict.averaging system/controlDict"),
                      ("solver_avg", solve_cmd)]
        st = cfg.storage
        if n > 1:
            steps.append(("reconstructPar", "reconstructPar -latestTime"))
            if st.keep_iterations:
                steps.append(("reconstructPar_keep",
                              "reconstructPar -time " + ",".join(str(k) for k in st.keep_iterations)))
        check_monitors(cfg, case, runner, foam, rep)
        storage_preflight(cfg, case, runner, dom, rep, float(ea.area) if ea is not None else
                          (dom.xmax - dom.xmin) * (dom.ymax - dom.ymin),
                          n_iterations=(rst["end_time"] - rst["start_time"]) if rst else None,
                          start_iteration=rst["start_time"] if rst else 0)
        # the start-up grace of the max-|U| check exists for the transient from the uniform
        # initial field; a restart from saved fields has none, so the check is active at once
        speed_after = 0 if rst else cfg.solver.divergence_speed_check_after
        speed_watch = divergence_speed_threshold(cfg, abl, dom) if foam.flavor == "foundation" else None
        if speed_watch is None:
            log.warning("max-|U| divergence watchdog is only available for OpenFOAM Foundation; "
                        "only NaN/continuity checks are active")
        rep.set("divergence_watch", {"nan_inf": True, "continuity_sum_local_limit": DIVERGED_CONTINUITY,
                                     **(speed_watch or {"max_speed": None}),
                                     "speed_check_after_iterations": speed_after,
                                     "restart": bool(rst)})
        rep.set("divergence", None)  # clear a stop recorded by an earlier attempt on the same case
        for name, cmd in steps:
            watch = solver.split()[0] if name in ("solver", "solver_avg") else None
            guard = None
            if watch:
                guard = RunStorageGuard(runner, runner.case_path(case), case, n, st.keep_latest,
                                        st.keep_iterations, purge_by_guard=bool(st.keep_iterations),
                                        min_free_vm_gb=st.min_free_disk_gb_vm,
                                        min_free_host_gb=st.min_free_disk_gb_host,
                                        check_interval_s=st.disk_check_interval_s,
                                        min_free_memory_mb=st.min_free_memory_mb,
                                        resource_log=case / "logs" / f"resources.{name}.csv")
            res = runner.run(case, name, cmd, watch_divergence=watch,
                             max_speed=speed_watch["max_speed"] if speed_watch and watch else None,
                             speed_after=speed_after, guard=guard)
            if res.watch is not None:
                rep.set(f"divergence_watch_{name}", res.watch)
            if res.storage is not None:
                rep.set(f"storage_{name}", res.storage)
                if res.storage.get("missing_kept"):
                    log.error("kept iterations missing after %s: %s", name, res.storage["missing_kept"])
            if res.stopped:
                rep.set("status", f"stopped_disk:{name}")
                rep.set("storage_stop", res.stopped)
                raise PipelineError(f"{name} stopped by the storage guard ({res.stopped}). See {res.log_path}")
            if res.diverged:
                rep.set("status", f"diverged:{name}")
                rep.set("divergence", res.diverged)
                raise PipelineError(f"{name} diverged ({res.diverged}); stopped. See {res.log_path}")
            if not res.ok:
                rep.set("status", f"failed:{name}")
                raise PipelineError(f"{name} failed; see {res.log_path}")
        slog = parse_solver_log(solver_log_text(case))
        items = ["postProcessing"]
        if cfg.openfoam.retrieve_fields and slog.iterations:
            items += ["constant/polyMesh", f"{slog.iterations[-1]:g}", "system", "constant"]
        runner.pull(case, items)
        if n > 1 and not st.keep_decomposed:
            runner.shell_capture(f"rm -rf {runner.case_path(case)}/processor*")
        rep.set("status", "solved")

    if "post" in stages:
        result = postprocess(cfg, site, frame, direction, phi, abl, case, rep)
        return result
    return rep.data


def divergence_speed_threshold(cfg: Config, abl: ABLProfile, dom: Domain) -> dict[str, float]:
    """Max-|U| divergence threshold = solver.divergence_max_speed_factor x the inflow speed at
    the domain top (the largest speed the inflow profile prescribes). Detection of numerical
    blow-up only: not a convergence criterion and not a wind-hazard class."""
    top = float(abl.velocity(dom.zmax - dom.zmin))
    f = cfg.solver.divergence_max_speed_factor
    return {"max_speed": f * top, "factor": f, "inflow_speed_at_domain_top": top,
            "domain_top_m": dom.zmax - dom.zmin,
            "speed_check_after_iterations": cfg.solver.divergence_speed_check_after}


@dataclass
class MeshSource:
    """Reuse the mesh of an existing case (runner side, only read) for a NEW calculation from new
    initial fields: e.g. a sensitivity run that changes only z0. Unlike Restart, no field and no
    processor data is inherited."""
    source: str          # case directory name on the runner side (holds constant/polyMesh)


# files generated by build_case that define the mesh (constant/geometry/* is added)
MESH_DEFINING = ("system/blockMeshDict", "system/snappyHexMeshDict")
# report entries that must match the source (geometry frame, direction, background grid)
MESH_META_KEYS = ("direction_deg", "frame")
MESH_DOMAIN_KEYS = ("rotation_deg", "extent", "cells_blockMesh", "first_cell_height", "z_ratio", "inside_point")


class MeshCopyRefused(PipelineError):
    pass


def _sha_remote(runner: FoamRunner, base: str, rels: list[str]) -> dict[str, str]:
    import shlex

    q = shlex.quote
    out = runner.shell_capture(f"cd {q(base)} && sha256sum {' '.join(q(r) for r in rels)} 2>&1; true", timeout=1800)
    res = {}
    for ln in out.splitlines():
        parts = ln.split("  ", 1)
        if len(parts) == 2 and len(parts[0]) == 64:
            res[parts[1].strip()] = parts[0]
    return res


def _polymesh_digest(runner: FoamRunner, base: str) -> tuple[str, int]:
    """SHA-256 over the sorted per-file SHA-256 list of constant/polyMesh (without sets/)."""
    import hashlib
    import shlex

    out = runner.shell_capture(
        f"cd {shlex.quote(base)} && find constant/polyMesh -path constant/polyMesh/sets -prune -o -type f -print "
        "| LC_ALL=C sort | xargs -d '\\n' sha256sum; true", timeout=1800)
    lines = sorted(ln.strip() for ln in out.splitlines() if len(ln.split("  ", 1)[0]) == 64)
    return hashlib.sha256("\n".join(lines).encode()).hexdigest(), len(lines)


def prepare_mesh_copy(cfg: Config, case: Path, runner: FoamRunner, rep: Report, dom: Domain,
                      ms: MeshSource) -> dict[str, object]:
    """Give the new ``case`` the mesh of ``ms.source`` instead of meshing:
    1. the generated mesh-defining files (blockMeshDict, snappyHexMeshDict, constant/geometry/*) must be
       byte-identical to the source's (SHA-256, same set of geometry files), and the frame (CRS, origin),
       wind direction and background grid recorded in the source report must match;
    2. the case is pushed to a new runner-side directory; constant/polyMesh is hard-linked from the
       source (read-only use: OpenFOAM does not modify a static mesh; checkMesh sets are written
       separately), every file is verified (SHA-256 digest of the file list);
    3. checkMesh runs on the copy; the cell count must equal the source's;
    4. the source mesh digest is re-checked afterwards (unchanged).
    The solve stage then starts from the new case's own 0/ fields (decomposePar as usual)."""
    import hashlib
    import shlex

    q = shlex.quote
    wd = runner.workdir()
    src = f"{wd}/{ms.source}"
    dst = runner.case_path(case)
    if src == dst:
        raise MeshCopyRefused("mesh source and target are the same case")
    if runner.shell_capture(f"test -e {q(dst)} && echo EXISTS; true").strip():
        raise MeshCopyRefused(f"runner-side target {dst} exists; refusing to overwrite it")
    if runner.shell_capture(f"test -f {q(src)}/constant/polyMesh/owner && echo OK; true").strip() != "OK":
        raise MeshCopyRefused(f"source {ms.source} has no serial mesh constant/polyMesh")
    # 1. files
    geo_local = sorted(str(p.relative_to(case)) for p in (case / "constant/geometry").glob("*") if p.is_file())
    geo_remote = sorted(f"constant/geometry/{n}" for n in runner.shell_capture(
        f"cd {q(src)}/constant/geometry 2>/dev/null && ls -1; true").split())
    if geo_local != geo_remote:
        raise MeshCopyRefused(f"geometry files differ: new {geo_local} vs source {geo_remote}")
    rels = [r for r in MESH_DEFINING if (case / r).exists()] + geo_local
    local = {r: hashlib.sha256((case / r).read_bytes()).hexdigest() for r in rels}
    remote = _sha_remote(runner, src, rels)
    diff = [r for r in rels if remote.get(r) != local[r]]
    if diff:
        raise MeshCopyRefused(f"mesh-defining files differ from (or are missing in) the source: {diff}")
    # frame / direction / background grid from the source report
    try:
        src_rep = json.loads(runner.shell_capture(f"cat {q(src)}/windhazard_report.json"))
    except ValueError:
        raise MeshCopyRefused(f"cannot read {ms.source}/windhazard_report.json") from None
    mism = [k for k in MESH_META_KEYS if json.dumps(src_rep.get(k), sort_keys=True, default=str)
            != json.dumps(rep.data.get(k), sort_keys=True, default=str)]
    sd, nd = src_rep.get("domain") or {}, dom.describe()
    mism += [f"domain.{k}" for k in MESH_DOMAIN_KEYS
             if json.dumps(sd.get(k), default=float) != json.dumps(_jsonable_tree(nd.get(k)), default=float)]
    if mism:
        raise MeshCopyRefused(f"frame / direction / background grid differ from the source: {mism}")
    # cell count of the source mesh: from the owner file header (always present, ascii header)
    import re as _re

    hdr = runner.shell_capture(f"head -c 4000 {q(src)}/constant/polyMesh/owner | grep -a nCells; true")
    m = _re.search(r"nCells:\s*(\d+)", hdr)
    src_cells = int(m.group(1)) if m else (src_rep.get("mesh_check") or {}).get("n_cells")
    if src_cells is None:
        raise MeshCopyRefused(f"cannot determine the cell count of {ms.source}")
    # 2. copy
    digest_before, n_files = _polymesh_digest(runner, src)
    runner.push_case(case)
    script = (f"set -e; cd {q(dst)}; rm -rf constant/polyMesh; cp -al {q(src)}/constant/polyMesh constant/polyMesh; "
              "rm -rf constant/polyMesh/sets; echo DONE")
    if "DONE" not in runner.shell_capture(script, timeout=1800):
        raise PipelineError("mesh copy on the runner failed")
    digest_copy, n_copy = _polymesh_digest(runner, dst)
    if digest_copy != digest_before or n_copy != n_files:
        raise PipelineError("copied mesh does not match the source (SHA-256)")
    # 3. checkMesh on the copy
    res = runner.run(case, "checkMesh", "checkMesh")
    if not res.ok:
        raise PipelineError(f"checkMesh failed on the copied mesh; see {res.log_path}")
    mc = parse_checkmesh((case / "logs" / "log.checkMesh").read_text())
    rep.set("mesh_check", {**asdict(mc), "copied_from": ms.source})
    if not mc.ok:
        raise PipelineError(f"checkMesh reported problems on the copied mesh: {mc.flagged_lines}")
    if src_cells is not None and int(src_cells) != mc.n_cells:
        raise PipelineError(f"copied mesh has {mc.n_cells} cells, the source {src_cells}")
    # 4. source unchanged
    digest_after, _ = _polymesh_digest(runner, src)
    if digest_after != digest_before:
        raise PipelineError("the source mesh changed during the copy (SHA-256); stop and check the source")
    info = {"source": ms.source, "identical_files_checked": {r: local[r] for r in rels},
            "checked_report_keys": list(MESH_META_KEYS) + [f"domain.{k}" for k in MESH_DOMAIN_KEYS],
            "polyMesh_sha256_of_file_list": digest_before, "polyMesh_files": n_files,
            "mesh": "hard-linked from the source (read only); checkMesh sets kept separate",
            "source_unchanged_after_copy": True, "n_cells": mc.n_cells, "source_n_cells": src_cells,
            "initial_fields": "new (this case's 0/), nothing inherited"}
    meta_path = case / "windhazard_case.json"
    meta = json.loads(meta_path.read_text())
    meta["mesh_source"] = info
    meta_path.write_text(json.dumps(meta, indent=2, default=float))
    rep.set("mesh_source", info)
    return info


def _jsonable_tree(o: object) -> object:
    return json.loads(json.dumps(o, default=_jsonable))


@dataclass
class Restart:
    """Continue a saved parallel run in a NEW case: the source case (runner side) is only read."""
    source: str          # case directory name on the runner side (holds processor*/<start_time>)
    start_time: int
    end_time: int


# files that define the mesh, the boundary conditions and the numerics: a restart is allowed
# only if the newly generated ones are identical to the source's (controlDict may differ:
# it holds the recording/saving settings and endTime)
RESTART_IDENTICAL = ("system/blockMeshDict", "system/snappyHexMeshDict", "system/fvSchemes",
                     "system/fvSolution", "system/decomposeParDict", "constant/momentumTransport",
                     "constant/physicalProperties")


def _restart_files(case: Path) -> list[str]:
    rels = [r for r in RESTART_IDENTICAL if (case / r).exists()]
    rels += sorted(str(p.relative_to(case)) for d in ("0", "constant/geometry") for p in (case / d).glob("*")
                   if p.is_file())
    return rels


def prepare_restart(cfg: Config, case: Path, runner: FoamRunner, foam: FoamInstall, rep: Report,
                    rs: Restart) -> dict[str, object]:
    """Set up ``case`` to continue the source run from ``rs.start_time``:
    1. the generated mesh/BC/numerics files must be byte-identical to the source's (SHA-256),
    2. the case is pushed to a new runner-side directory (never the source),
    3. the mesh is hard-linked from the source (read-only use; checkMesh sets are separate) and
       processor*/<start_time> is COPIED (the solver never touches the source fields),
    4. the copy is verified (SHA-256), checkMesh runs on the inherited mesh, monitor points are
       checked against it."""
    import hashlib
    import shlex

    n = cfg.openfoam.n_procs
    wd = runner.workdir()
    src = f"{wd}/{rs.source}"
    dst = runner.case_path(case)
    if src == dst:
        raise RestartRefused("restart source and target are the same case")
    if rs.end_time <= rs.start_time:
        raise RestartRefused("restart end_time must be after start_time")
    q = shlex.quote
    if runner.shell_capture(f"test -e {q(dst)} && echo EXISTS; true").strip():
        raise RestartRefused(f"runner-side target {dst} exists; refusing to overwrite it")
    procs = sorted(runner.shell_capture(f"cd {q(src)} && ls -d processor* 2>/dev/null; true").split())
    if len(procs) != n:
        raise RestartRefused(f"source has {len(procs)} processor directories, openfoam.n_procs = {n}")
    t = f"{rs.start_time:g}"
    for pdir in procs:
        if runner.shell_capture(f"test -d {q(src)}/{pdir}/{t} && test -d {q(src)}/{pdir}/constant/polyMesh "
                                f"&& echo OK; true").strip() != "OK":
            raise RestartRefused(f"source {pdir} lacks time {t} or its decomposed mesh")
    if runner.shell_capture(f"test -f {q(src)}/constant/polyMesh/owner && echo OK; true").strip() != "OK":
        raise RestartRefused("source lacks the serial mesh constant/polyMesh (needed for the monitor check)")
    # 1. identical mesh / BC / numerics definitions
    rels = _restart_files(case)
    local = {r: hashlib.sha256((case / r).read_bytes()).hexdigest() for r in rels}
    out = runner.shell_capture(f"cd {q(src)} && sha256sum {' '.join(q(r) for r in rels)} 2>&1; true")
    remote = {}
    for ln in out.splitlines():
        parts = ln.split("  ", 1)
        if len(parts) == 2 and len(parts[0]) == 64:
            remote[parts[1].strip()] = parts[0]
    diff = [r for r in rels if remote.get(r) != local[r]]
    if diff:
        raise RestartRefused("restart refused: these generated files differ from (or are missing in) the "
                            f"source case, i.e. mesh/BC/numerics would change: {diff}")
    # 2./3. new runner-side case; hard-linked mesh, copied start fields
    runner.push_case(case)
    script = (f"set -e; cd {q(dst)}; cp -al {q(src)}/constant/polyMesh constant/polyMesh; "
              "rm -rf constant/polyMesh/sets; "
              f"for p in {' '.join(procs)}; do mkdir -p $p; cp -al {q(src)}/$p/constant $p/constant; "
              f"rm -rf $p/constant/polyMesh/sets; cp -a {q(src)}/$p/{t} $p/{t}; done; echo DONE")
    if "DONE" not in runner.shell_capture(script, timeout=1800):
        raise PipelineError("restart setup on the runner failed")
    chk = runner.shell_capture(
        f"cd {q(src)} && find {' '.join(f'{p}/{t}' for p in procs)} -type f | sort | xargs -d '\\n' sha256sum "
        f"> /tmp/wh_rs_src.sha && cd {q(dst)} && sha256sum -c --quiet /tmp/wh_rs_src.sha && echo COPY_OK; "
        "rm -f /tmp/wh_rs_src.sha", timeout=1800)
    if "COPY_OK" not in chk:
        raise PipelineError(f"copied start fields do not match the source: {chk[-500:]}")
    # 4. inherited mesh
    res = runner.run(case, "checkMesh", "checkMesh")
    if not res.ok:
        raise PipelineError(f"checkMesh failed on the inherited mesh; see {res.log_path}")
    mc = parse_checkmesh((case / "logs" / "log.checkMesh").read_text())
    rep.set("mesh_check", {**asdict(mc), "inherited_from": rs.source})
    if not mc.ok:
        raise PipelineError(f"checkMesh reported problems on the inherited mesh: {mc.flagged_lines}")
    info = {"source": rs.source, "start_time": rs.start_time, "end_time": rs.end_time,
            "identical_files_checked": rels, "n_procs": n, "start_fields": "copied (sha256 verified)",
            "mesh": "hard-linked from the source (read only); checkMesh sets kept separate",
            "n_cells": mc.n_cells}
    meta_path = case / "windhazard_case.json"
    meta = json.loads(meta_path.read_text())
    meta["restart"] = info
    meta_path.write_text(json.dumps(meta, indent=2, default=float))
    rep.set("restart", info)
    check_monitors(cfg, case, runner, foam, rep)
    return info


MONITOR_CHECK = """FoamFile {{ format ascii; class dictionary; object monitorCheck; }}
// one-time check that every monitor point lies in a cell of the mesh (windhazard)
monitorCheck
{{
    type            probes;
    libs            ("libsampling.so");
    fields          (p);
    #include        "monitorLocations"
}}
"""


def check_monitors(cfg: Config, case: Path, runner: FoamRunner, foam: FoamInstall, rep: Report) -> None:
    """Keep only monitor points that lie in a cell of the actual mesh (probes at time 0,
    OpenFOAM writes -VGREAT for locations outside the mesh). Done once per case."""
    meta_path = case / "windhazard_case.json"
    meta = json.loads(meta_path.read_text())
    mon = meta.get("monitors")
    if not mon or not mon.get("points") or mon.get("fluid_check"):
        return
    (case / "system" / "monitorCheck").write_text(MONITOR_CHECK.format())
    runner.push_files(case, ["system/monitorCheck", "system/monitorLocations"])
    util = "foamPostProcess" if foam.flavor == "foundation" else "postProcess"
    res = runner.run(case, "monitorCheck", f"rm -rf postProcessing/monitorCheck && {util} -dict system/monitorCheck -time 0")
    if not res.ok:
        raise PipelineError(f"monitor point check failed; see {res.log_path}")
    runner.pull(case, ["postProcessing/monitorCheck"])
    found = parse_probe_check((case / "postProcessing/monitorCheck/0/p").read_text())
    pts = mon["points"]
    if len(found) != len(pts):
        raise PipelineError(f"monitor check returned {len(found)} values for {len(pts)} points")
    in_fluid = [p for p, ok in zip(pts, found) if ok]
    dropped = [p["name"] for p, ok in zip(pts, found) if not ok]
    keep = in_fluid[: cfg.monitoring.max_points]        # planned in priority order incl. a reserve
    if not keep:
        raise PipelineError("no monitor point lies in a fluid cell of the mesh")
    from .cfd.monitoring import probe_locations_text

    (case / "system" / "monitorLocations").write_text(probe_locations_text([tuple(p["cfd"]) for p in keep]))
    runner.push_files(case, ["system/monitorLocations"])
    mon["points"] = keep
    mon["fluid_check"] = {"n_checked": len(pts), "n_in_fluid_cells": len(in_fluid), "n_used": len(keep),
                          "n_reserve_unused": len(in_fluid) - len(keep), "dropped_not_in_mesh": dropped,
                          "method": f"{util} probes at time 0 on the actual mesh"}
    meta["monitors"] = mon
    meta_path.write_text(json.dumps(meta, indent=2, default=float))
    rep.set("monitors", {"n_points": len(keep), **mon["fluid_check"], "use_for_convergence": False})
    if dropped:
        log.warning("%d monitor points are not in a fluid cell and were dropped: %s", len(dropped), dropped[:10])


def _plane_points_estimate(cfg: Config, area_m2: float, case: Path) -> int:
    """Evaluation-plane sample points: from an existing sample if any, else from the area and
    the ground cell size of the evaluation area (measured ~4.5 points per cell, USJ)."""
    for sub in ("sample_eval", "sample_snapshots"):
        d = case / "postProcessing" / sub
        if d.is_dir():
            try:
                f = next(latest_time_dir(d).iterdir())
                return sum(1 for ln in open(f) if not ln.startswith("#"))
            except (StopIteration, Exception):
                pass
    m = cfg.mesh
    lv = max([a.level for a in m.area_refinements if a.area == "evaluation_area"] or [m.building_level[1]])
    h = m.base_cell_size / 2 ** lv
    return int(area_m2 / h**2 * 4.5)


def mesh_preflight(cfg: Config, runner: FoamRunner, dom: Domain, rep: Report) -> dict[str, object]:
    """Before meshing: memory (snappyHexMesh peak, solver) and mesh disk from the upper cell
    estimates (estimate x (1 + mesh.cell_estimate_margin)) against the VM's free memory and disk."""
    est = estimate_mesh_resources(cells=dom.estimated_cells, cells_peak=dom.cells_before_removal_upper)
    mem = remote_memory_bytes(runner)
    vm_free = remote_free_bytes(runner, runner.workdir())
    stop, warn = check_mesh_resources(est, mem, vm_free, cfg.storage.min_free_disk_gb_vm)
    out = {**est, "cells_upper": dom.estimated_cells, "cells_before_removal_upper": dom.cells_before_removal_upper,
           "vm_memory": mem, "vm_free_bytes": vm_free, "ok": not stop, "reasons": stop, "warnings": warn}
    rep.set("mesh_preflight", out)
    for w in warn:
        log.warning(w)
    log.info("mesh: est. cells %s (peak %s), snappy %.2f GB, solver %.2f GB, mesh %.2f GB on the VM",
             f"{dom.estimated_cells:,}", f"{dom.cells_before_removal_upper:,}", est["snappy_memory_bytes"] / GB,
             est["solver_memory_bytes"] / GB, est["mesh_disk_bytes"] / GB)
    if stop:
        rep.set("status", "failed:mesh_preflight")
        raise PipelineError("not enough VM resources to mesh: " + "; ".join(stop))
    return out


def storage_preflight(cfg: Config, case: Path, runner: FoamRunner, dom: Domain, rep: Report,
                      eval_area_m2: float, n_iterations: int | None = None,
                      start_iteration: int = 0) -> dict[str, object]:
    """Estimate the disk a solve needs on the VM and the host and refuse to start if either
    would fall below the configured minimum free space."""
    st = cfg.storage
    mc = rep.data.get("mesh_check") or {}
    n_cells = int(mc.get("n_cells") or dom.describe()["estimated_cells"])  # type: ignore[union-attr, call-overload]
    av = cfg.solver.averaging
    iters = n_iterations or (av.spinup_iterations + av.average_iterations if av.enabled
                             else cfg.solver.max_iterations)
    meta = json.loads((case / "windhazard_case.json").read_text())
    n_mon = len((meta.get("monitors") or {}).get("points") or [])
    mon_scalars = sum(3 if f == "U" else 1 for f in cfg.monitoring.fields)
    n_legacy = len(meta.get("probe_order") or [])
    req = estimate_run_disk(
        n_cells=n_cells, n_procs=cfg.openfoam.n_procs, write_format=cfg.openfoam.write_format,
        n_iterations=iters, write_interval=cfg.solver.write_interval, keep_latest=st.keep_latest,
        n_keep=len(st.keep_iterations), plane_snapshot_interval=st.plane_snapshot_interval,
        plane_snapshot_start=st.plane_snapshot_start, start_iteration=start_iteration,
        plane_points=_plane_points_estimate(cfg, eval_area_m2, case),
        n_probe_points=n_legacy + n_mon, n_probe_scalars=max(5, mon_scalars), retrieve_fields=cfg.openfoam.retrieve_fields)
    vm_free = remote_free_bytes(runner, runner.workdir())
    host_free = host_free_bytes(case)
    reasons = check_free_space(req, vm_free, host_free, st.min_free_disk_gb_vm, st.min_free_disk_gb_host)
    out = {**req, "n_cells": n_cells, "vm_free_bytes": vm_free, "host_free_bytes": host_free,
           "vm_needed_GB": round(req["vm_bytes"] / GB, 3), "host_needed_GB": round(req["host_bytes"] / GB, 3),
           "vm_free_GB": round(vm_free / GB, 2), "host_free_GB": round(host_free / GB, 2),
           "min_free_vm_GB": st.min_free_disk_gb_vm, "min_free_host_GB": st.min_free_disk_gb_host,
           "ok": not reasons, "reasons": reasons}
    rep.set("storage_preflight", out)
    log.info("disk: VM needs %.2f GB (free %.2f), host needs %.2f GB (free %.2f)",
             req["vm_bytes"] / GB, vm_free / GB, req["host_bytes"] / GB, host_free / GB)
    if reasons:
        rep.set("status", "failed:storage_preflight")
        raise PipelineError("not enough disk space to start the solve: " + "; ".join(reasons))
    return out


def solver_log_text(case: Path) -> str:
    """Solver log of all phases (spin-up and, if used, averaging) in order."""
    parts = [case / "logs" / "log.solver", case / "logs" / "log.solver_avg"]
    return "\n".join(p.read_text() for p in parts if p.exists())


def postprocess(cfg: Config, site: SiteModel, frame: LocalFrame | None, direction: float, phi: float,
                abl: ABLProfile, case: Path, rep: Report) -> dict[str, object]:
    conv_cfg = cfg.solver.convergence
    slog = parse_solver_log(solver_log_text(case))
    meta = json.loads((case / "windhazard_case.json").read_text())
    order: list[str] = meta["probe_order"]
    av = cfg.solver.averaging
    mon_idx = [i for i, g in enumerate(order) if g == "monitor"]
    speeds = None
    times = np.array([])
    abl_checks: dict[str, object] = {}
    field_probes: dict[str, np.ndarray] = {}
    for fname in conv_cfg.plateau_fields:
        loaded = load_probes(case, fname, vector=False)
        if loaded is not None:
            field_probes[fname] = loaded[1][:, mon_idx]
    loaded_u = load_probes(case, "U", vector=True)
    if loaded_u is not None:
        times, U = loaded_u
        speeds = np.linalg.norm(U, axis=2)[:, mon_idx]
        # inflow profile: last sample, or the mean over the averaging window
        sel = times > av.spinup_iterations if av.enabled else np.arange(len(times)) == len(times) - 1
        for group in ("inlet", "far", "centre"):
            idx = [i for i, g in enumerate(order) if g == group]
            if not idx:
                continue
            heights = np.array([meta["probe_groups"][group][k][2] for k in range(len(idx))])
            uh = np.linalg.norm(U[sel][:, idx, :2].mean(axis=0), axis=1)
            abl_checks[group] = abl_profile_check(heights, uh, abl)
    conv = assess_convergence(slog, conv_cfg.residuals, speeds, conv_cfg.probe_window,
                              conv_cfg.probe_rel_tolerance, conv_cfg.max_continuity_error,
                              conv_cfg.plateau_fields, conv_cfg.plateau_rel_tolerance, field_probes)
    rep.set("convergence", asdict(conv))
    rep.set("abl_profile_check", abl_checks)
    st = cfg.storage
    snap_root = case / "postProcessing" / "sample_snapshots"
    if st.plane_snapshot_interval and slog.iterations:
        found = sorted(float(d.name) for d in snap_root.iterdir() if d.is_dir() and _is_number(d.name)) \
            if snap_root.is_dir() else []
        first = int((meta.get("restart") or {}).get("start_time", 0))
        last = int(slog.iterations[-1])
        av_ = cfg.solver.averaging
        planned = int((meta.get("restart") or {}).get("end_time") or
                      (av_.spinup_iterations + av_.average_iterations if av_.enabled else cfg.solver.max_iterations))
        win = snapshot_window(found, first + 1 if st.plane_snapshot_start is None else st.plane_snapshot_start,
                              last, st.plane_snapshot_interval, st.plane_snapshot_start)
        rep.set("plane_snapshots", {"start": st.plane_snapshot_start, "interval": st.plane_snapshot_interval,
                                    "first_iteration": first, "last_iteration": last,
                                    "planned_last_iteration": planned,
                                    **win})
        if not win["complete"] or last < planned:
            log.warning("evaluation-plane snapshots: %s of %s expected (run ended at iteration %s)",
                        win["n_found"], win["n_expected"], last)
    accepted = conv.converged
    mon_pts = (meta.get("monitors") or {}).get("points") or []
    mon_u = load_probes(case, "U", vector=True, function="monitors") if mon_pts else None
    if mon_u is not None:
        from .cfd.monitoring import monitor_statistics

        mt, mu = mon_u
        first = (av.spinup_iterations + 1 if av.enabled
                 else float(mt[-1]) - max(conv_cfg.probe_window, (float(mt[-1]) - float(mt[0])) / 2) + 1)
        rep.set("monitoring", monitor_statistics(mt, mu, mon_pts, first, cfg.output.unsteady_sigma_threshold))
    method = "steady"
    if av.enabled:
        method = "iteration_average"
        if speeds is None:
            raise PipelineError("averaging enabled but no probe data found")
        avr = assess_averaging(slog, times, speeds, av.spinup_iterations, av.mean_rel_tolerance,
                               conv_cfg.max_continuity_error)
        rep.set("averaging", {**asdict(avr), "note": "average over SIMPLE iterations (pseudo-time), "
                              "not a physical time average"})
        accepted = avr.stationary

    sample_dir = latest_time_dir(case / "postProcessing" / "sample_eval")
    cols = read_raw_surface(sample_dir)
    ea = evaluation_area(cfg, frame)
    ex0, ey0, ex1, ey1 = ea.bounds
    grid = EvalGrid.from_bbox(ex0, ex1, ey0, ey1, cfg.output.map_resolution)
    fps = site.footprints()
    extra = {"sigma_V": speed_std_from_prime2mean(cols, "UMean", "UPrime2Mean")} if av.enabled else None
    sf = to_grid(cols, phi, grid, fps, apply_mask=cfg.output.building_mask,
                 vector="UMean" if av.enabled else "U", extra=extra)
    outside = ~shapely.contains_xy(ea, *grid.centers())   # non-rectangular evaluation areas
    for arr in (sf.speed, sf.ux, sf.uy, sf.uz, *sf.extras.values()):
        arr[outside] = np.nan
    u_inflow = float(abl.velocity(cfg.output.evaluation_height))
    ratio = sf.speed / u_inflow
    # iteration averaging: flag grid points whose iteration spread exceeds the threshold
    thr = cfg.output.unsteady_sigma_threshold
    unsteady = None
    if av.enabled:
        sig = sf.extras["sigma_V"]
        unsteady = np.where(np.isnan(sig), False, sig > thr)

    label = f"{cfg.target.region_name}_{int(round(direction)):03d}{direction_label(direction)}"
    if meta.get("restart"):   # continuation: keep the outputs of the source run
        label += f"_it{meta['restart']['start_time'] + 1}-{int(slog.iterations[-1]) if slog.iterations else 0}"
    if av.enabled:
        label += "_avg"   # keep steady and averaged outputs apart
    if cfg.output.label_suffix:
        label += f"_{cfg.output.label_suffix}"
    h_tag = f"{cfg.output.evaluation_height:g}m".replace(".", "p")
    out = REPO_ROOT / "outputs"
    _refuse_foreign_outputs(out / "reports" / f"{label}_report.json", rep.data.get("config_hash"), case)
    status = "ok" if accepted else "NOT CONVERGED"
    what = "iteration-averaged mean wind speed" if av.enabled else "mean wind speed"
    title = (f"{cfg.target.region_name}: {what} at {cfg.output.evaluation_height:g} m AGL, "
             f"wind from {direction:g}° ({direction_label(direction)}), Uref={abl.u_ref:g} m/s @ {abl.z_ref:g} m"
             + ("" if accepted else "  [NOT CONVERGED]"))
    files: dict[str, str] = {}
    fmts = cfg.output.output_formats
    if "PNG" in fmts:
        p = out / "maps" / f"{label}_{h_tag}.png"
        write_png(p, grid, sf.speed, fps, title=title, uref=abl.u_ref, zref=abl.z_ref,
                  eval_h=cfg.output.evaluation_height, direction=direction,
                  cmap=cfg.output.colormap, vmax=cfg.output.vmax, hatch_mask=unsteady,
                  caution_threshold=thr if unsteady is not None else None)
        files["png"] = str(p)
        if av.enabled:
            p = out / "maps" / f"{label}_{h_tag}_sigma.png"
            write_png(p, grid, sf.extras["sigma_V"], fps,
                      title=(f"{cfg.target.region_name}: spread (std) of wind speed over averaged iterations "
                             f"at {cfg.output.evaluation_height:g} m AGL - indicator of unsteadiness, not turbulence"),
                      uref=abl.u_ref, zref=abl.z_ref, eval_h=cfg.output.evaluation_height,
                      direction=direction, cmap="magma", vmax=None,
                      label=f"Iteration std of wind speed σ_V [m/s] at {cfg.output.evaluation_height:g} m",
                      hatch_mask=unsteady, caution_threshold=thr)
            files["png_sigma"] = str(p)
            p = out / "maps" / f"{label}_{h_tag}_caution.png"
            write_flag_png(p, grid, unsteady, ~np.isnan(sf.speed), fps,
                           title=(f"{cfg.target.region_name}: caution area (low confidence) at "
                                  f"{cfg.output.evaluation_height:g} m AGL, wind from {direction:g}°"
                                  + ("" if accepted else "  [NOT CONVERGED]")),
                           uref=abl.u_ref, zref=abl.z_ref, direction=direction, threshold=thr)
            files["png_caution"] = str(p)
    if "CSV" in fmts:
        p = out / "fields" / f"{label}_{h_tag}.csv"
        fields = {"V_m_s": sf.speed, "Ux_m_s": sf.ux, "Uy_m_s": sf.uy, "Uz_m_s": sf.uz,
                  "V_over_inflow_at_same_height": ratio}
        if av.enabled and unsteady is not None:
            fields["sigma_V_iter_m_s"] = sf.extras["sigma_V"]
            fields["unsteady_low_confidence"] = np.where(np.isnan(sf.speed), np.nan, unsteady.astype(float))
        write_csv(p, grid, fields, frame)
        files["csv"] = str(p)
    if "GeoTIFF" in fmts:
        if frame is None:
            raise PipelineError("GeoTIFF requested but no geographic frame is defined")
        p = out / "fields" / f"{label}_{h_tag}.tif"
        write_geotiff(p, grid, sf.speed, frame, {
            "units": "m/s", "metric": "mean_wind_speed", "evaluation_height_m_agl": cfg.output.evaluation_height,
            "wind_direction_deg_from": direction, "reference_wind_speed": abl.u_ref,
            "reference_height": abl.z_ref, "converged": accepted, "method": method, "config_hash": config_hash(cfg),
            "disclaimer": "steady RANS scenario, mean speed, not peak gust, not validated",
            "unsteady_sigma_threshold_m_s": thr if av.enabled else None,
        }, extra_bands=None if unsteady is None else {
            "sigma_V_iter_m_s": sf.extras["sigma_V"],
            "unsteady_low_confidence": np.where(np.isnan(sf.speed), np.nan, unsteady.astype(float)),
        })
        files["geotiff"] = str(p)
    valid = sf.speed[~np.isnan(sf.speed)]
    confidence = None
    if unsteady is not None:
        ok = ~np.isnan(sf.speed)
        rel, unc = ok & ~unsteady, ok & unsteady
        imax = np.nanargmax(np.where(ok, sf.speed, -np.inf))
        confidence = {
            "sigma_threshold_m_s": thr,
            "unsteady_area_fraction": float(unc.sum() / ok.sum()),
            "V_max_reliable": float(sf.speed[rel].max()) if rel.any() else None,
            "V_max_unsteady": float(sf.speed[unc].max()) if unc.any() else None,
            "sigma_at_V_max": float(sf.extras["sigma_V"].ravel()[imax]),
            "note": "convergence criterion not relaxed; flagged area marks where the iteration "
                    "average is not reliable",
        }
    summary = {
        "label": label, "status": status, "method": method, "files": files,
        "n_surface_samples": sf.n_samples,
        "grid": {"nx": grid.nx, "ny": grid.ny, "res": grid.res},
        "masked_fraction": float(np.isnan(sf.speed).mean()),
        "V_stats": {"min": float(valid.min()), "max": float(valid.max()), "mean": float(valid.mean())}
        if valid.size else None,
        "inflow_speed_at_eval_height": u_inflow,
        "confidence": confidence,
    }
    rep.set("post", summary)
    rep.set("status", "completed" if accepted else "completed_not_converged")
    report_copy = out / "reports" / f"{label}_report.json"
    report_copy.parent.mkdir(parents=True, exist_ok=True)
    report_copy.write_text(json.dumps(rep.data, indent=2, ensure_ascii=False, default=_jsonable))
    if not math.isfinite(summary["inflow_speed_at_eval_height"]):  # type: ignore[arg-type]
        raise PipelineError("inflow speed at evaluation height is not finite")
    return rep.data


def _is_number(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def _refuse_foreign_outputs(report_copy: Path, config_hash: object, case: Path) -> None:
    """Outputs are named by region/direction/label. Never overwrite the outputs of another
    configuration or case (e.g. a sensitivity variant with the same label): set
    output.label_suffix to keep them apart."""
    if not report_copy.exists():
        return
    try:
        old = json.loads(report_copy.read_text())
    except (OSError, ValueError):
        raise PipelineError(f"{report_copy} exists and cannot be read; refusing to overwrite its outputs") from None
    old_case = (old.get("case_meta") or {}).get("case_dir") or old.get("case")
    same = old.get("config_hash") == config_hash
    if not same:
        raise PipelineError(
            f"outputs named like {report_copy.name} already exist from another configuration "
            f"(config hash {str(old.get('config_hash'))[:8]} vs {str(config_hash)[:8]}{', case ' + str(old_case) if old_case else ''}); "
            "set output.label_suffix to keep both")


def run(cfg: Config, stages: tuple[str, ...] = STAGES, case_dir: Path | None = None,
        foam: FoamInstall | None = None, restart: "Restart | None" = None,
        mesh_from: "MeshSource | None" = None) -> list[dict[str, object]]:
    out = REPO_ROOT / "outputs" / "reports"
    site, frame = prepare(cfg, out / (cfg.target.region_name or "region"))
    oc = cfg.openfoam
    runner = make_runner(oc.runner, oc.instance, oc.remote_workdir)
    needs_foam = any(s in stages for s in ("mesh", "solve"))
    if foam is None or needs_foam:
        foam = runner.detect(oc.bashrc)
    log.info("OpenFOAM: %s %s (%s)", foam.flavor, foam.version, foam.bashrc)
    if restart is not None and len(cfg.wind.wind_directions) != 1:
        raise PipelineError("a restart continues one saved run: the config must have one wind direction")
    if mesh_from is not None and len(cfg.wind.wind_directions) != 1:
        raise PipelineError("--mesh-from reuses one direction's mesh: the config must have one wind direction")
    return [run_direction(cfg, site, frame, d, runner, foam, stages, case_dir, restart, mesh_from)
            for d in cfg.wind.wind_directions]


def snapshot_window(found: list[int] | list[float], start: int, end: int, interval: int | None,
                    first: int | None) -> dict[str, object]:
    """Completeness of the snapshots in [start, end]: expected = multiples of ``interval`` in the
    window (from storage.plane_snapshot_start if later). A run that stopped early (divergence,
    a guard) or a window outside the saved range gives an incomplete window: the maps are still
    made from what exists but are labelled INCOMPLETE; fewer than 2 snapshots is refused
    (snapshot_speed_stats)."""
    t = [int(round(float(x))) for x in found]
    if not interval:
        return {"n_found": len(t), "n_expected": None, "complete": True, "missing": []}
    lo = max(start, first or start)
    expected = [k for k in range((lo + interval - 1) // interval * interval, end + 1, interval)]
    missing = [k for k in expected if k not in set(t)]
    return {"n_found": len(t), "n_expected": len(expected), "interval": interval, "complete": not missing,
            "missing": missing[:20] + (["..."] if len(missing) > 20 else [])}


def snapshot_maps(cfg: Config, snap_dir: Path, start: int, end: int, direction: float,
                  converged: bool = False) -> dict[str, object]:
    """Maps of the iteration-snapshot mean / std of |U| on the evaluation plane between
    ``start`` and ``end`` (pseudo-time, not physical time) with the caution area
    (σ_V > output.unsteady_sigma_threshold): PNG (mean with caution hatch, σ_V, caution only),
    CSV and GeoTIFF. Uses saved snapshots only (no computation)."""
    from .postprocessing.snapshots import snapshot_speed_stats

    site, frame = prepare(cfg, REPO_ROOT / "outputs" / "reports" / (cfg.target.region_name or "region"))
    phi = local_to_cfd_angle(direction)
    thr = cfg.output.unsteady_sigma_threshold
    st = snapshot_speed_stats(snap_dir, start, end)
    n = len(st.times)
    ea = evaluation_area(cfg, frame)
    ex0, ey0, ex1, ey1 = ea.bounds
    grid = EvalGrid.from_bbox(ex0, ex1, ey0, ey1, cfg.output.map_resolution)
    fps = site.footprints()
    sf = to_grid(st.cols, phi, grid, fps, apply_mask=cfg.output.building_mask, vector="U",
                 extra={"v_mean": st.v_mean, "v_std": st.v_std, "v_first": st.v_mean_first,
                        "v_second": st.v_mean_second})
    outside = ~shapely.contains_xy(ea, *grid.centers())
    invalid = outside | np.isnan(sf.speed)
    Vm, sig, V1, V2 = (np.where(invalid, np.nan, sf.extras[k]) for k in ("v_mean", "v_std", "v_first", "v_second"))
    ok = ~np.isnan(Vm)
    flag = np.where(ok, sig > thr, False)
    lab = f"{cfg.target.region_name}_{int(round(direction)):03d}{direction_label(direction)}_snapavg{start}-{end}"
    if cfg.output.label_suffix:
        lab += f"_{cfg.output.label_suffix}"
    window = snapshot_window(st.times, start, end, cfg.storage.plane_snapshot_interval, cfg.storage.plane_snapshot_start)
    h_tag = f"{cfg.output.evaluation_height:g}m".replace(".", "p")
    nc = "" if converged else " [NOT CONVERGED]"
    note = (f"mean of |U| over {n} snapshots ({st.times[0]}-{st.times[-1]}); iterations are pseudo-time, "
            "NOT a physical time average")
    if not window["complete"]:
        note += f"; INCOMPLETE WINDOW: {window['n_found']} of {window['n_expected']} expected snapshots"
    w = cfg.wind
    out = REPO_ROOT / "outputs"
    files = {}
    p = out / "maps" / f"{lab}_{h_tag}.png"
    write_png(p, grid, Vm, fps, title=f"{cfg.target.region_name}: iteration-snapshot mean of |U| at "
              f"{cfg.output.evaluation_height:g} m AGL, wind from {direction:g}°{nc} - {note}",
              uref=w.reference_wind_speed, zref=w.reference_height, eval_h=cfg.output.evaluation_height,
              direction=direction, cmap=cfg.output.colormap, vmax=cfg.output.vmax, hatch_mask=flag,
              caution_threshold=thr, label=f"Iteration-snapshot mean of |U| [m/s] at {cfg.output.evaluation_height:g} m")
    files["png"] = str(p)
    p = out / "maps" / f"{lab}_{h_tag}_sigma.png"
    write_png(p, grid, sig, fps, title=f"{cfg.target.region_name}: std of |U| over iteration snapshots "
              f"(σ_V) at {cfg.output.evaluation_height:g} m, wind from {direction:g}°{nc} - spread over "
              "solver iterations, not turbulence or gusts",
              uref=w.reference_wind_speed, zref=w.reference_height, eval_h=cfg.output.evaluation_height,
              direction=direction, cmap="magma", vmax=None, hatch_mask=flag, caution_threshold=thr,
              label="Iteration std of |U|, σ_V [m/s]")
    files["png_sigma"] = str(p)
    p = out / "maps" / f"{lab}_{h_tag}_caution.png"
    write_flag_png(p, grid, flag, ok, fps, title=f"{cfg.target.region_name}: caution area (low confidence) "
                   f"at {cfg.output.evaluation_height:g} m, wind from {direction:g}°{nc}; {note}",
                   uref=w.reference_wind_speed, zref=w.reference_height, direction=direction, threshold=thr)
    files["png_caution"] = str(p)
    flag_f = np.where(ok, flag.astype(float), np.nan)
    p = out / "fields" / f"{lab}_{h_tag}.csv"
    write_csv(p, grid, {"V_iter_mean_m_s": Vm, "sigma_V_iter_m_s": sig, "V_mean_first_half_m_s": V1,
                        "V_mean_second_half_m_s": V2, "low_confidence_sigma_gt_thr": flag_f}, frame)
    files["csv"] = str(p)
    if frame is not None:
        p = out / "fields" / f"{lab}_{h_tag}.tif"
        write_geotiff(p, grid, Vm, frame, {
            "units": "m/s", "metric": "iteration_snapshot_mean_of_speed",
            "evaluation_height_m_agl": cfg.output.evaluation_height, "wind_direction_deg_from": direction,
            "reference_wind_speed": w.reference_wind_speed, "reference_height": w.reference_height,
            "converged": converged, "method": "iteration_snapshot_statistics", "snapshots": st.times,
            "note": note, "unsteady_sigma_threshold_m_s": thr,
            "disclaimer": "steady RANS scenario, mean speed, not peak gust, not validated"},
            extra_bands={"sigma_V_iter_m_s": sig, "low_confidence_sigma_gt_thr": flag_f,
                         "V_mean_first_half_m_s": V1, "V_mean_second_half_m_s": V2})
        files["geotiff"] = str(p)
    dh = V2 - V1
    return {"snapshots": st.times, "split_after": st.split_time, "window": window, "files": files, "threshold_m_s": thr,
            "n_valid": int(ok.sum()), "n_caution": int(flag.sum()), "caution_area_m2": float(flag.sum() * grid.res ** 2),
            "sigma_max": float(np.nanmax(sig)), "half_diff_max_abs": float(np.nanmax(np.abs(dh))),
            "half_diff_mean_abs": float(np.nanmean(np.abs(dh)))}
