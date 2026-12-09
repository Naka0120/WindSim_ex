"""controlDict for the reproduction run 2250 -> (stop on divergence). Numerics untouched:
only end time, write control and function objects differ from the ext run."""
import json, re, sys
from pathlib import Path
import numpy as np
from shapely.geometry import Point
from shapely import STRtree
from windhazard.config import load_config
from windhazard.region.crs import LocalFrame
from windhazard.geometry.loader import load_site

src = Path(sys.argv[1]).read_text(); dst = Path(sys.argv[2]); OUT = Path("outputs/reports/diag_usj_270")
src = re.sub(r"endTime\s+\d+;", "endTime         2420;", src)
src = re.sub(r"writeInterval\s+250;", "writeInterval   10;", src, count=1)
src = re.sub(r"purgeWrite\s+0;", "purgeWrite      8;", src)
# drop iteration-averaging objects (not needed here; function objects do not affect the solution)
for name in ("fieldAverage", "sample_avg"):
    m = re.search(rf"\n    {name}\n    \{{", src); assert m, name
    depth, i = 0, m.end() - 1
    while True:
        depth += {"{": 1, "}": -1}.get(src[i], 0); i += 1
        if depth == 0: break
    src = src[:m.start()] + src[i:]
assert "fieldAverage" not in src and "sample_avg" not in src

# dense probe grid around the east tower cluster (divergence origin), outside buildings
cfg = load_config(Path("config/usj.yaml")); fr = LocalFrame.from_config(cfg)
s = load_site(cfg, fr); s = s[0] if isinstance(s, tuple) else s
fp = [b.footprint for b in s.buildings]; tree = STRtree(fp)
pts = []
for z in (1.5, 5, 10, 20, 40, 70, 100, 130):
    for x in np.arange(440, 601, 10.0):
        for y in np.arange(280, 421, 10.0):
            p = Point(x, y)
            if any(s.buildings[j].height + 1.0 > z and fp[j].distance(p) < 1.0 for j in tree.query(p.buffer(1.0))):
                continue
            pts.append((float(x), float(y), float(z)))
json.dump(pts, open(OUT / "rep_probesC.json", "w"))
plist = "\n".join(f"            ({x:g} {y:g} {z:g})" for x, y, z in pts)
extra = f"""
    probesC
    {{
        type            probes;
        libs            ("libsampling.so");
        writeControl    timeStep;
        writeInterval   1;
        fields          (U p k epsilon nut);
        probeLocations
        (
{plist}
        );
    }}

    divPhi
    {{
        type            div;
        libs            ("libfieldFunctionObjects.so");
        field           phi;
        executeControl  timeStep;
        executeInterval 1;
        writeControl    writeTime;
    }}

    maxDiv
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   1;
        writeFields     false;
        log             false;
        cellZone        all;
        operation       maxMag;
        fields          (div(phi));
    }}

    maxFields
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   1;
        writeFields     false;
        log             false;
        cellZone        all;
        operation       maxMag;
        fields          (U p k epsilon nut);
    }}

    minFields
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   1;
        writeFields     false;
        log             false;
        cellZone        all;
        operation       min;
        fields          (k epsilon);
    }}
"""
i = src.rstrip().rfind("}")
dst.write_text(src[:i] + extra + "}\n")
print(len(pts), "dense probes")
