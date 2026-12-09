"""Rebuild the domain of existing meshed cases from their saved config and break the
current (old) a-priori cell estimate into its components."""
import json, sys
from pathlib import Path
import numpy as np
from pydantic import ValidationError
from windhazard.config import Config
from windhazard.pipeline import prepare
from windhazard.region.area import evaluation_area, data_extent
from windhazard.cfd.abl import local_to_cfd_angle
from windhazard.cfd.domain import build_domain

OUT = Path(sys.argv[1]); cases = sys.argv[2:]
for c in cases:
    r = json.loads((Path("cases") / c / "windhazard_report.json").read_text())
    raw = r["config"]; dropped = []
    while True:   # older configs: drop keys that no longer exist (quality-only settings), record them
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
    site, frame = prepare(cfg, OUT / "tmp")
    ea = evaluation_area(cfg, frame) if frame else None
    dom = build_domain(cfg, site, local_to_cfd_angle(r["direction_deg"]), ea, data_extent(cfg, ea) if frame else None)
    zf = dom.z_faces(); dx = (dom.xmax - dom.xmin) / dom.nx
    comp = {"background": dom.nx * dom.ny * dom.nz}
    for b in dom.refinement_boxes:
        lx = max(0.0, min(b.max[0], dom.xmax) - max(b.min[0], dom.xmin)); ly = max(0.0, min(b.max[1], dom.ymax) - max(b.min[1], dom.ymin))
        nzb = int(np.sum((zf[1:] > b.min[2]) & (zf[:-1] < b.max[2])))
        comp[f"box {b.name} L{b.level}"] = int((lx / dx) * (ly / dx) * nzb * (8**b.level - 1))
    for n, lv, m in dom.narrow_regions_cfd:
        comp[f"narrow {n} L{lv} vol={abs(m.volume):.0f}"] = int(abs(m.volume) / (dx / 2**lv)**3 * 7 / 8 * 2)
    if len(dom.buildings_cfd.faces):
        h = dx / 2**dom.building_level[1]
        comp[f"surface L{dom.building_level[1]} area={dom.buildings_cfd.area:.0f}"] = int(dom.buildings_cfd.area / h**2 * (1 + cfg.mesh.n_cells_between_levels) * 7 / 8)
    print(c, "dropped", dropped, dom.estimated_cells, json.dumps(comp, indent=0))
    print("  z faces", np.round(zf[:8], 2), "boxes", [(b.name, b.level, b.min, b.max) for b in dom.refinement_boxes])
