"""Cell / resource estimates for mesh-dependence candidates of a region config (no meshing).
Lengths of the grid (background cell, ground layer) are scaled by 1/r; refinement levels,
refinement extents and narrow-space rules are kept (systematic refinement of the cell sizes)."""
import copy, json, math, sys
from pathlib import Path
from windhazard.config import load_config
from windhazard.pipeline import prepare
from windhazard.region.area import evaluation_area, data_extent
from windhazard.cfd.abl import local_to_cfd_angle
from windhazard.cfd.domain import build_domain
from windhazard.storage import estimate_mesh_resources, GB

cfg0 = load_config(sys.argv[1]); out = Path(sys.argv[2]); direction = float(sys.argv[3])
site, frame = prepare(cfg0, out / "tmp")
ea = evaluation_area(cfg0, frame); de = data_extent(cfg0, ea)
rows = []
for label, r in [("coarse r=2^(2/3)", 2**(2/3)), ("coarse r=2^0.5", 2**0.5), ("coarse r=2^(1/3)", 2**(1/3)), ("coarse r=2^(1/4)", 2**0.25), ("reference", 1.0),
                 ("fine r=2^(1/4)", 2**-0.25), ("fine r=2^(1/3)", 2**(-1/3))]:
    cfg = copy.deepcopy(cfg0); m = cfg.mesh; m.max_cells = 10**9
    m.base_cell_size = cfg0.mesh.base_cell_size * r
    m.first_cell_height = cfg0.mesh.first_cell_height * r
    m.vertical_cells = max(4, round(cfg0.mesh.vertical_cells / r))
    dom = build_domain(cfg, site, local_to_cfd_angle(direction), ea, de)
    ce = dom.cell_estimate; res = estimate_mesh_resources(cells=dom.estimated_cells, cells_peak=dom.cells_before_removal_upper)
    lv_eval = max(a.level for a in m.area_refinements if a.area == "evaluation_area")
    row = dict(label=label, ratio=round(1/r, 3), base=round(m.base_cell_size, 2), eval_cell=round(m.base_cell_size / 2**lv_eval, 2),
               narrow_cell=round(m.base_cell_size / 2**m.gap_refinement.level, 2) if m.gap_refinement else None,
               ground_cell=round(m.first_cell_height / 2**lv_eval, 3), nz=m.vertical_cells,
               cells=ce.cells, cells_upper=dom.estimated_cells, peak_upper=dom.cells_before_removal_upper,
               snappy_GB=round(res["snappy_memory_bytes"] / GB, 2), solver_GB=round(res["solver_memory_bytes"] / GB, 2),
               mesh_disk_GB=round(res["mesh_disk_bytes"] / GB, 2))
    rows.append(row); print(json.dumps(row))
(out / "grid_candidates.json").write_text(json.dumps(rows, indent=1))
