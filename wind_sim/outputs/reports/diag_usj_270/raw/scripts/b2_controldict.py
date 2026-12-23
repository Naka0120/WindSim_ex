"""Build controlDict for the continuation run. Only end time, write control and function objects
change; fvSchemes / fvSolution / BCs / mesh are untouched."""
import json, re, sys
from pathlib import Path
import numpy as np

CASE = Path("cases/USJ_270deg_8714d17e"); OUT = Path("outputs/reports/diag_usj_270")
end_time = int(sys.argv[1]) if len(sys.argv) > 1 else 2500
src = (CASE / "system/controlDict").read_text()
pr = json.load(open(OUT / "ext_probes.json"))
pl = np.load(OUT / "plane_std.npy")
# B (max std, 1.5 m) and C (max std near east towers, 1.5 m) added explicitly
pr.append(["fluctB", 34.550648, -468.22953, 1.5, None, None])
c = (pl[:, 0] > 430) & (pl[:, 0] < 560) & (pl[:, 1] > 300) & (pl[:, 1] < 420)
i = np.where(c)[0][np.argmax(pl[c, 5])]
pr.append(["fluctC", float(pl[i, 0]), float(pl[i, 1]), 1.5, None, None])
json.dump(pr, open(OUT / "ext_probes_final.json", "w"), indent=0)

old = re.search(r"probeLocations\s*\((.*?)\n\s*\);", src, re.S).group(1)
new_pts = "\n".join(f"            ({p[1]:.4f} {p[2]:.4f} {p[3]:.3f})   // {p[0]}" for p in pr)
src = src.replace(old, old.rstrip() + "\n" + new_pts)
src = re.sub(r"endTime\s+\d+;", f"endTime         {end_time};", src)
src = re.sub(r"writeInterval\s+500;", "writeInterval   250;", src, count=1)
src = re.sub(r"purgeWrite\s+1;", "purgeWrite      0;", src)
src = src.replace("fields          (U k epsilon);", "fields          (U k epsilon p);")
# 1.5 m plane every 50 iterations
src = re.sub(r"(sample_eval\s*\{.*?)writeControl\s+writeTime;", r"\1writeControl        timeStep;\n        writeInterval       50;",
             src, count=1, flags=re.S)
extra = """
    fieldAverage
    {
        type            fieldAverage;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
        restartOnRestart no;
        mean            yes;
        prime2Mean      yes;
        base            iteration;
        fields          (U);
    }

    sample_avg
    {
        type                surfaces;
        libs                ("libsampling.so");
        writeControl        writeTime;
        surfaceFormat       raw;
        interpolationScheme cellPoint;
        fields              (UMean UPrime2Mean);
        surfaces
        {
            evalPlane
            {
                type        cutPlane;
                planeType   pointAndNormal;
                point       (0 0 1.5);
                normal      (0 0 1);
                interpolate true;
            }
        }
    }
"""
for patch in ("inlet", "outlet", "top", "sides", "ground", "buildings"):
    extra += f"""
    flow_{patch}
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   1;
        log             false;
        writeFields     false;
        select          patch;
        patch           {patch};
        operation       sum;
        fields          (phi);
    }}
"""
i = src.rstrip().rfind("}")
src = src[:i] + extra + "}\n"
Path(sys.argv[2] if len(sys.argv) > 2 else "/dev/stdout").write_text(src)
print(len(pr), "new probes")
