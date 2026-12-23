"""Command line interface: ``windhazard <command> -c config.yaml``."""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from .cfd.case_builder import FoamInstall
from .config import ConfigError, load_config, resolve_auto
from .pipeline import STAGES, PipelineError, run


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="windhazard")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("check", "detect", "run", "region", "fetch", "snapmap", "archive"):
        p = sub.add_parser(name)
        p.add_argument("-c", "--config", required=True)
        p.add_argument("-v", "--verbose", action="store_true")
        if name == "fetch":
            p.add_argument("--dry-run", action="store_true", help="list files and sizes only")
        if name == "region":
            p.add_argument("--no-basemap", action="store_true", help="do not download GSI tiles")
        if name == "snapmap":
            p.add_argument("--snapshots", type=Path, required=True,
                           help="directory with one sub-directory per iteration (e.g. postProcessing/sample_snapshots)")
            p.add_argument("--start", type=int, required=True)
            p.add_argument("--end", type=int, required=True)
            p.add_argument("--direction", type=float, required=True)
        if name == "archive":
            p.add_argument("--cases", nargs="+", required=True, help="case directory names on the runner side")
            p.add_argument("--name", required=True, help="archive name")
            p.add_argument("--delete", action="store_true",
                           help="after a successful verification, delete the cases (asks for confirmation; "
                                "needs storage.archive.delete_after_verify: true)")
        if name == "run":
            p.add_argument("--stages", default=",".join(STAGES),
                           help=f"comma separated subset of {STAGES}")
            p.add_argument("--case-dir", type=Path, default=None)
            p.add_argument("--restart-from", default=None,
                           help="continue a saved parallel run: case directory name on the runner side "
                                "(only read; a new case is created). Stages: case,solve,post")
            p.add_argument("--restart-time", type=int, default=None, help="iteration to continue from")
            p.add_argument("--mesh-from", default=None,
                           help="new run (new initial fields) on the mesh of an existing case: case directory "
                                "name on the runner side (only read; mesh-defining files must be identical)")
            p.add_argument("--end-time", type=int, default=None, help="last iteration of the continuation")
            p.add_argument("--offline-foam", default=None,
                           help="build case without OpenFOAM, e.g. 'foundation:13' (stage 'case' only)")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    try:
        cfg = load_config(args.config)
        if args.cmd == "check":
            resolve_auto(cfg)
            print(f"OK: {args.config} ({' <- '.join(cfg.source_files)})")
            return 0
        if args.cmd == "region":
            from .region.report import region_report

            print(json.dumps(region_report(cfg, basemap=not args.no_basemap), indent=2, ensure_ascii=False))
            return 0
        if args.cmd == "fetch":
            from .data.fetch import fetch_for_config

            print(json.dumps(fetch_for_config(cfg, dry_run=args.dry_run), indent=2, ensure_ascii=False))
            return 0
        if args.cmd == "detect":
            from .cfd.runner import make_runner

            oc = cfg.openfoam
            foam = make_runner(oc.runner, oc.instance, oc.remote_workdir).detect(oc.bashrc)
            print(json.dumps(foam.__dict__, indent=2))
            return 0
        if args.cmd == "snapmap":
            from .pipeline import snapshot_maps

            print(json.dumps(snapshot_maps(cfg, args.snapshots, args.start, args.end, args.direction),
                             indent=2, ensure_ascii=False))
            return 0
        if args.cmd == "archive":
            return _archive(cfg, args)
        stages = tuple(s for s in args.stages.split(",") if s)
        bad = set(stages) - set(STAGES)
        if bad:
            ap.error(f"unknown stages {bad}")
        foam = None
        if args.offline_foam:
            flavor, version = args.offline_foam.split(":")
            foam = FoamInstall(flavor, version, "<offline>")
        restart = None
        if args.restart_from:
            from .pipeline import Restart

            if args.restart_time is None or args.end_time is None:
                ap.error("--restart-from needs --restart-time and --end-time")
            restart = Restart(args.restart_from, args.restart_time, args.end_time)
        mesh_from = None
        if args.mesh_from:
            from .pipeline import MeshSource

            mesh_from = MeshSource(args.mesh_from)
        results = run(cfg, stages, args.case_dir, foam, restart, mesh_from)
        for r in results:
            print(json.dumps({"status": r.get("status"), "post": r.get("post")}, indent=2, ensure_ascii=False))
        return 0 if all(r.get("status") in ("completed", "completed_not_converged", "case_built", "meshed", "solved",
                                            "restart_prepared") for r in results) else 2
    except (ConfigError, PipelineError) as exc:
        logging.getLogger("windhazard").error("%s", exc)
        return 1


def _archive(cfg: object, args: argparse.Namespace) -> int:
    """Archive cases to the host with full verification. Deletion only on --delete, with
    storage.archive.delete_after_verify true, a passed verification and a typed 'yes'."""
    from .cfd.runner import make_runner
    from .provenance import REPO_ROOT
    from .storage import StorageError, archive_cases, delete_archived

    oc, st = cfg.openfoam, cfg.storage  # type: ignore[attr-defined]
    runner = make_runner(oc.runner, oc.instance, oc.remote_workdir)
    target = Path(st.archive.target_dir)
    target = target if target.is_absolute() else REPO_ROOT / target
    try:
        res = archive_cases(runner, runner.workdir(), args.cases, args.name, target, st.archive.compress,
                            st.min_free_disk_gb_host)
    except StorageError as exc:
        logging.getLogger("windhazard").error("%s", exc)
        return 1
    print(json.dumps({k: v for k, v in res.items()}, indent=1, ensure_ascii=False))
    if not res["ok"]:
        logging.getLogger("windhazard").error("verification FAILED: nothing deleted")
        return 1
    if not args.delete:
        print("verified; nothing deleted (use --delete to delete after confirmation)")
        return 0
    if not st.archive.delete_after_verify:
        logging.getLogger("windhazard").error("storage.archive.delete_after_verify is false: nothing deleted")
        return 1
    if not sys.stdin.isatty():
        logging.getLogger("windhazard").error("deletion needs an interactive confirmation: nothing deleted")
        return 1
    ans = input(f"delete {args.cases} in {runner.workdir()} (verified archive {res['archive']})? type 'yes': ")
    if ans.strip() != "yes":
        print("not confirmed: nothing deleted")
        return 0
    try:
        print("deleted:", delete_archived(runner, target / f"{args.name}.verify.json"))
    except StorageError as exc:
        logging.getLogger("windhazard").error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
