"""Per-hotspot context: buildings, gap regions, cell sizes, flow (recirculation), 1.5 m streamlines."""
import sys, json, re
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from scipy.interpolate import griddata
from shapely.geometry import box

from windhazard.config import load_config
from windhazard.region.crs import LocalFrame
from windhazard.geometry.loader import load_site
from windhazard.cfd.domain import gap_regions

T = Path(sys.argv[1]); OUT = Path(sys.argv[2])


def read_internal(path):
    b = path.read_bytes()
    m = re.search(rb"internalField\s+nonuniform\s+", b)
    m2 = re.compile(rb"List<(scalar|vector)>\s*(\d+)\s*\(").search(b, m.end())
    nc = 3 if m2.group(1) == b"vector" else 1
    a = np.frombuffer(b, "<f8", int(m2.group(2)) * nc, m2.end())
    return a.reshape(-1, 3) if nc == 3 else a


cfg = load_config(Path("config/usj.yaml"))
frame = LocalFrame.from_config(cfg)
site = load_site(cfg, frame)
site = site[0] if isinstance(site, tuple) else site
gmesh, gst = gap_regions(site, cfg.mesh.gap_refinement)

C = read_internal(T / "C"); V = read_internal(T / "V"); U = read_internal(T / "U")
dv = np.abs(read_internal(T / "div(phi)")) * V; tot = dv.sum()
Q = read_internal(T / "Q"); nut = read_internal(T / "nut")
pl = np.load(OUT / "plane_std.npy")  # x y V1000 V1500 V2000 std
P = np.loadtxt(T.parent.parent.parent.parent / "dummy") if False else None

spots = {"A_NW_eval(-240,150)": (-300, 100, -160, 200),
         "B_S_outside(40,-480)": (-40, -540, 140, -420),
         "C_E_towers(500,350)": (430, 300, 560, 420),
         "D_W_eval(-240,-80)": (-290, -120, -190, -40)}
res = {}
for name, (x0, y0, x1, y1) in spots.items():
    r = {}
    inb = (C[:, 0] >= x0) & (C[:, 0] <= x1) & (C[:, 1] >= y0) & (C[:, 1] <= y1)
    r["imbalance_share"] = float(dv[inb].sum() / tot)
    top = inb & (dv > np.percentile(dv[inb], 99))
    h = np.cbrt(V[top]); r["top1pct_cell_size_m"] = [float(h.min()), float(np.median(h)), float(h.max())]
    r["top1pct_z_range"] = [float(C[top, 2].min()), float(np.median(C[top, 2])), float(C[top, 2].max())]
    r["top1pct_in_gap_region"] = float(np.mean(gmesh.contains(C[top]))) if top.sum() < 20000 else None
    low = inb & (C[:, 2] < 20)
    r["frac_reverse_Ux_below20m"] = float((U[low, 0] < 0).mean())
    r["speed_below20m_mean"] = float(np.linalg.norm(U[low], axis=1).mean())
    bx = box(x0, y0, x1, y1).buffer(60)
    bl = [(b.name, round(b.height, 1), round(b.footprint.area), round(b.footprint.distance(box(x0, y0, x1, y1)), 1))
          for b in site.buildings if b.footprint.intersects(bx)]
    r["buildings_within_60m"] = sorted(bl, key=lambda t: -t[1])[:8]
    r["n_buildings_within_60m"] = len(bl)
    s = (pl[:, 0] >= x0) & (pl[:, 0] <= x1) & (pl[:, 1] >= y0) & (pl[:, 1] <= y1)
    r["plane_std_max"] = float(pl[s, 5].max()); r["plane_std_p90"] = float(np.percentile(pl[s, 5], 90))
    res[name] = r
    # zoom plot: 1.5 m V2000 + streamlines + std contour + buildings
    pad = 80; X0, Y0, X1, Y1 = x0 - pad, y0 - pad, x1 + pad, y1 + pad
    gx, gy = np.meshgrid(np.linspace(X0, X1, 220), np.linspace(Y0, Y1, 220))
    sel = (pl[:, 0] > X0 - 10) & (pl[:, 0] < X1 + 10) & (pl[:, 1] > Y0 - 10) & (pl[:, 1] < Y1 + 10)
    fig, axs = plt.subplots(1, 2, figsize=(14, 6.5))
    raw = np.loadtxt(Path("cases/USJ_270deg_8714d17e/postProcessing/sample_eval/2000/evalPlane.xy"))
    rs = (raw[:, 0] > X0 - 10) & (raw[:, 0] < X1 + 10) & (raw[:, 1] > Y0 - 10) & (raw[:, 1] < Y1 + 10)
    ux = griddata(raw[rs, :2], raw[rs, 3], (gx, gy)); uy = griddata(raw[rs, :2], raw[rs, 4], (gx, gy))
    vs = griddata(pl[sel, :2], pl[sel, 4], (gx, gy)); sd = griddata(pl[sel, :2], pl[sel, 5], (gx, gy))
    polys = [np.asarray(b.footprint.exterior.coords) for b in site.buildings if b.footprint.intersects(box(X0, Y0, X1, Y1))]
    hts = [b.height for b in site.buildings if b.footprint.intersects(box(X0, Y0, X1, Y1))]
    for a, fld, lab, cm, vmax in ((axs[0], vs, "V at 1.5 m, it 2000 [m/s] + streamlines", "viridis", 14),
                                  (axs[1], sd, "std of V over it 1000/1500/2000 [m/s]", "magma_r", 1.0)):
        im = a.pcolormesh(gx, gy, fld, cmap=cm, vmin=0, vmax=vmax, shading="auto"); fig.colorbar(im, ax=a, shrink=.8)
        a.streamplot(gx, gy, np.nan_to_num(ux), np.nan_to_num(uy), color="w" if cm == "viridis" else "0.4", density=1.6, linewidth=.5, arrowsize=.6)
        pc = PolyCollection(polys, facecolor="0.75", edgecolor="k", lw=.5); a.add_collection(pc)
        for p, hh in zip(polys, hts):
            if hh > 15: a.text(p[:, 0].mean(), p[:, 1].mean(), f"{hh:.0f}", fontsize=7, ha="center")
        a.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], "c--", lw=.8)
        a.set_xlim(X0, X1); a.set_ylim(Y0, Y1); a.set_aspect("equal"); a.set_title(lab, fontsize=9)
    fig.suptitle(f"{name}: wind from W (+x). building heights [m] labelled")
    fig.tight_layout(); fig.savefig(OUT / f"spot_{name.split('_')[0]}.png", dpi=105); plt.close(fig)
res["gap_stats"] = {k: v for k, v in gst.items() if k != "gap_width_m"}
(OUT / "a3.json").write_text(json.dumps(res, indent=1, ensure_ascii=False))
print(json.dumps(res, indent=1, ensure_ascii=False))
