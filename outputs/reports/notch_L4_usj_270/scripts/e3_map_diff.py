"""1.5 m map: new mesh (gaps + notches L4) vs archived old mesh (gaps only), both at iteration 2000."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from shapely import contains_xy, union_all, distance, points
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from windhazard.config import load_config
from windhazard.region.crs import LocalFrame
from windhazard.geometry.loader import load_site
from windhazard.cfd.domain import notch_polygons
OUT = Path('outputs/reports/notch_L4_usj_270')
rd = lambda p: np.genfromtxt(p, delimiter=',', names=True)
n = rd('outputs/fields/USJ_270W_1p5m.csv'); o = rd('outputs/archive/USJ_270_mesh_gaps_only_8714d17e/USJ_270W_1p5m.csv')
assert (n['x_local_m'] == o['x_local_m']).all() and (n['y_local_m'] == o['y_local_m']).all()
x, y = n['x_local_m'], n['y_local_m']; Vn, Vo = n['V_m_s'], o['V_m_s']
ok = np.isfinite(Vn) & np.isfinite(Vo)
d = Vn - Vo; rate = d / np.maximum(Vo, 0.5)
cfg = load_config(Path('config/usj.yaml')); fr = LocalFrame.from_config(cfg); s = load_site(cfg, fr); s = s[0] if isinstance(s, tuple) else s
regs, notches = notch_polygons(s, cfg.mesh.notch_refinement)
R = union_all([g for g, _ in regs]); inR = contains_xy(R, x, y)
w = np.load('outputs/reports/diag_usj_270/win_plane.npy')  # x y V2000 Vmean sigma(2001-2250) ...
dist, idx = cKDTree(w[:, :2]).query(np.c_[x, y]); sig = np.where(dist < 1.5, w[idx, 4], np.nan)
def st(m):
    m = m & ok; a = np.abs(d[m])
    return dict(n=int(m.sum()), mean_old=float(Vo[m].mean()), mean_new=float(Vn[m].mean()), mean_diff=float(d[m].mean()),
                mean_abs_diff=float(a.mean()), p95_abs=float(np.percentile(a, 95)), max_abs=float(a.max()),
                frac_abs_gt_0p5=float((a > 0.5).mean()), frac_abs_gt_1=float((a > 1).mean()),
                std_diff=float(d[m].std()), mean_abs_rate_Vold_floor0p5=float(np.abs(rate[m]).mean()),
                max_old=float(Vo[m].max()), max_new=float(Vn[m].max()))
res = {'valid_points': int(ok.sum()), 'nan_new': int(np.isnan(Vn).sum()), 'nan_old': int(np.isnan(Vo).sum()),
       'all': st(np.ones_like(ok)), 'in_notch_regions': st(inR), 'outside_notch_regions': st(~inR)}
i = int(np.nanargmax(np.where(ok, np.abs(d), np.nan)))
res['max_abs_at'] = dict(x=float(x[i]), y=float(y[i]), old=float(Vo[i]), new=float(Vn[i]), in_notch_region=bool(inR[i]))
m = ok & np.isfinite(sig)
res['vs_iteration_sigma_old_mesh_2001_2250'] = dict(n=int(m.sum()), median_sigma=float(np.median(sig[m])),
    frac_absdiff_gt_sigma=float((np.abs(d[m]) > sig[m]).mean()), frac_absdiff_gt_3sigma=float((np.abs(d[m]) > 3 * sig[m]).mean()))
dd = distance(R, points(x, y))
for a, b in [(0, 1e-9), (1e-9, 10), (10, 30), (30, 100), (100, 1e9)]:
    mm = (dd >= a) & (dd < b) & ok if a else (dd == 0) & ok
    res[f'dist_to_notch_region_{a:g}_{b:g}m'] = dict(n=int(mm.sum()), mean_abs_diff=float(np.abs(d[mm]).mean()) if mm.sum() else None,
                                                    p95_abs=float(np.percentile(np.abs(d[mm]), 95)) if mm.sum() else None)
json.dump(res, open(OUT / 'map_diff.json', 'w'), indent=1); print(json.dumps(res, indent=1))
xs, ys = np.unique(x), np.unique(y); ix, iy = np.searchsorted(xs, x), np.searchsorted(ys, y)
fig, ax = plt.subplots(1, 3, figsize=(19, 6.3))
for a, (v, tt, cm, lo, hi) in zip(ax, [(Vo, 'old mesh (gaps only)  V [m/s]', 'viridis', 0, 14), (Vn, 'new mesh (gaps + notches L4)  V [m/s]', 'viridis', 0, 14), (d, 'new - old  [m/s]', 'RdBu_r', -2, 2)]):
    Z = np.full((ys.size, xs.size), np.nan); Z[iy, ix] = v
    im = a.imshow(Z, origin='lower', extent=[xs[0] - 1, xs[-1] + 1, ys[0] - 1, ys[-1] + 1], cmap=cm, vmin=lo, vmax=hi); a.set_title(tt); plt.colorbar(im, ax=a, shrink=.8)
    for g, _ in regs:
        b = g.bounds
        if b[0] < 300 and b[2] > -300 and b[1] < 300 and b[3] > -300: a.plot(*g.exterior.xy, c='k', lw=.6)
    a.set_xlim(-300, 300); a.set_ylim(-300, 300); a.set_aspect('equal'); a.set_xlabel('x local [m]')
fig.suptitle('USJ 270deg, mean wind speed at 1.5 m, iteration 2000 (neither run meets the residual criteria). Black: notch refinement regions')
fig.tight_layout(); fig.savefig(OUT / 'map_diff.png', dpi=110)
