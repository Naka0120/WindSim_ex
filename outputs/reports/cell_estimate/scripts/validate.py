"""Validate the a-priori cell estimate against meshed cases (checkMesh / snappyHexMesh logs).
usage: validate.py <out dir> <case>...   (cases/<case>/windhazard_report.json + logs)"""
import json, re, sys, time
from pathlib import Path
from pydantic import ValidationError
from windhazard.config import Config
from windhazard.pipeline import prepare
from windhazard.region.area import evaluation_area, data_extent
from windhazard.cfd.abl import local_to_cfd_angle
from windhazard.cfd.domain import build_domain

OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
rows = []
for c in sys.argv[2:]:
    case = Path("cases") / c
    r = json.loads((case / "windhazard_report.json").read_text())
    raw = r["config"]; dropped = []
    while True:   # older configs: drop keys that no longer exist (mesh-quality-only settings); recorded
        try:
            cfg = Config.model_validate(raw); break
        except ValidationError as e:
            ex = [er["loc"] for er in e.errors() if er["type"] == "extra_forbidden"]
            if not ex: raise
            for loc in ex:
                d = raw
                for k in loc[:-1]: d = d[k]
                d.pop(loc[-1]); dropped.append(".".join(map(str, loc)))
    cfg.mesh.max_cells = 10**9
    cfg.target.target_area_confirmed = True      # analysis only (the areas were confirmed when meshed)
    site, frame = prepare(cfg, OUT / "tmp")
    ea = evaluation_area(cfg, frame) if frame else None
    t0 = time.time()
    dom = build_domain(cfg, site, local_to_cfd_angle(r["direction_deg"]), ea, data_extent(cfg, ea) if frame else None)
    dt = time.time() - t0
    ce = dom.cell_estimate
    actual = int(re.search(r"^\s+cells:\s+(\d+)", (case / "logs/log.checkMesh").read_text(), re.M).group(1))
    snap = case / "logs/log.snappyHexMesh"
    peak, lv_actual = None, {}
    if snap.exists():
        t = snap.read_text()
        peak = max(int(x) for x in re.findall(r"cells:(\d+)", t))
        blk = t.split("Cells per refinement level:")[-1].splitlines()[1:]
        for ln in blk:
            m = re.match(r"^\s+(\d+)\s+(\d+)\s*$", ln)
            if not m: break
            lv_actual[m.group(1)] = int(m.group(2))
    else:
        peak = actual
    old = r["domain"]["estimated_cells"]
    row = dict(case=c, dropped_config_keys=dropped, actual=actual, actual_peak=peak,
               old_estimate=old, old_rel_err=round(old / actual - 1, 4),
               new_estimate=ce.cells, new_rel_err=round(ce.cells / actual - 1, 4),
               new_before_removal=ce.cells_before_removal,
               new_peak_rel_err=round(ce.cells_before_removal / peak - 1, 4),
               by_level_new=ce.by_level, by_level_actual=lv_actual, pixel_m=ce.pixel_m, seconds=round(dt, 1))
    rows.append(row)
    print(json.dumps(row))
(OUT / "validation.json").write_text(json.dumps(rows, indent=1))
