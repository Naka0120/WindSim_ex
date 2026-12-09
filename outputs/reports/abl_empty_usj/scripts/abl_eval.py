"""Empty-domain ABL horizontal homogeneity per z0 (USJ vertical grid and ground refinement).

usage: abl_eval.py <out dir> <report.json>...   (outputs/reports/USJ_abl_empty_270W_z0_*_report.json)
Compares the inlet, centre (evaluation area, refined ground cells) and far (downstream lateral
corner, background cells) probe columns with the Richards-Hoxey profile of the same z0, and the
1.5 m plane over the evaluation area (CSV of the run) with U(1.5 m).
Probe values are CELL values (no interpolation): a probe at 1.5 m in a cell 1-2 m returns the
cell-centre value at 1.5 m; in an 8 m background cell it returns the 4 m cell-centre value.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
rows = {}
for rp in sys.argv[2:]:
    r = json.loads(Path(rp).read_text())
    abl = r["abl"]; z0 = abl["z0"]; us = abl["u_star"]; k = abl["kappa"]
    U = lambda z: us / k * math.log((z + z0) / z0)
    conv = r["convergence"]
    out = {"z0": z0, "u_star": us, "n_cells": r["mesh_check"]["n_cells"], "converged": conv["converged"],
           "n_iterations": conv["n_iterations"], "final_residuals": conv["final_residuals"],
           "columns": {g: [{"z": c["z"], "U_sim": round(c["U_sim"], 3), "U_theory": round(c["U_theory"], 3),
                            "rel_error_pct": round(100 * c["rel_error"], 2)} for c in rows_]
                       for g, rows_ in r["abl_profile_check"].items()}}
    # centre vs inlet (horizontal homogeneity, same heights)
    ci = {c["z"]: c["U_sim"] for c in r["abl_profile_check"]["inlet"]}
    out["centre_vs_inlet_pct"] = {c["z"]: round(100 * (c["U_sim"] / ci[c["z"]] - 1), 2)
                                  for c in r["abl_profile_check"].get("centre", [])}
    out["far_vs_inlet_pct"] = {c["z"]: round(100 * (c["U_sim"] / ci[c["z"]] - 1), 2)
                               for c in r["abl_profile_check"]["far"]}
    csv = Path(r["post"]["files"]["csv"])
    d = np.genfromtxt(csv, delimiter=",", names=True)
    V = d["V_m_s"]; ok = np.isfinite(V); x = d["x_local_m"][ok]; V = V[ok]
    u15 = U(1.5)
    bins = np.linspace(x.min(), x.max(), 7)
    out["plane_1p5"] = {"theory": round(u15, 3), "mean": round(float(V.mean()), 3), "min": round(float(V.min()), 3),
                        "max": round(float(V.max()), 3), "mean_rel_error_pct": round(100 * (V.mean() / u15 - 1), 2),
                        "along_x": [{"x": round(float(0.5 * (a + b)), 1),
                                     "mean": round(float(V[(x >= a) & (x < b)].mean()), 3)}
                                    for a, b in zip(bins[:-1], bins[1:])]}
    rows[f"z0={z0:g}"] = out
(OUT / "abl_homogeneity.json").write_text(json.dumps(rows, indent=1))
for k_, v in rows.items():
    print(k_, "cells", v["n_cells"], "conv", v["converged"], v["n_iterations"], "plane", v["plane_1p5"]["theory"],
          v["plane_1p5"]["mean"], v["plane_1p5"]["mean_rel_error_pct"], "%")
    for g, cols in v["columns"].items():
        print("   ", g, [(c["z"], c["U_sim"], c["rel_error_pct"]) for c in cols])
    print("    centre vs inlet", v["centre_vs_inlet_pct"], " far vs inlet", v["far_vs_inlet_pct"])
    print("    along x", [(a["x"], a["mean"]) for a in v["plane_1p5"]["along_x"]])
