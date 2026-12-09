"""ParaView check of a windhazard case (generic; nothing region-specific is hard-coded).

Opens <case>/system/controlDict with the OpenFOAM reader (no .foam file is added to the case)
and builds the pipelines for the visual checks of docs/paraview_check.md:

  1 buildings     building patch + domain outline
  2 mesh_plane    mesh on a horizontal slice at the evaluation height (surface with edges)
  3 mesh_section  mesh on vertical slices through the --poi points (gaps / notches)
  4 speed_plane   |U| at the evaluation height (same colour range as the maps)
  5 streamlines   stream tracer seeded on a line upstream of the buildings
  6 boundaries    |U| on inlet / outlet / sides / top

Interactive (ParaView GUI): View > Python Shell > Run Script, or
    paraview --script=scripts/paraview/windhazard_check.py -- --case cases/<case> [...]
Screenshots without a GUI (for preparation only; the visual check is the user's):
    /Applications/ParaView-6.1.0.app/Contents/bin/pvbatch scripts/paraview/windhazard_check.py \
        --case cases/<case> --screenshots outputs/paraview/<case>
Coordinates are in the CFD frame of the case (flow = +x); for a west wind (270 deg) the CFD frame
equals the local frame of the maps.
"""

import argparse
import os
import sys

from paraview.simple import (CellDatatoPointData, ColorBy, GetActiveViewOrCreate, GetColorTransferFunction, Hide,
                             Line, OpenFOAMReader, Outline, Render, ResetCamera, SaveScreenshot, Show,
                             Slice, StreamTracerWithCustomSource, ExtractBlock)


def parse(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, help="case directory (holds system/controlDict)")
    ap.add_argument("--z", type=float, default=1.5, help="evaluation height above ground [m]")
    ap.add_argument("--vmax", type=float, default=14.0, help="upper end of the |U| colour range [m/s]")
    ap.add_argument("--poi", action="append", default=[],
                    help="point of interest 'x,y' for vertical mesh sections (repeatable)")
    ap.add_argument("--seed", default=None,
                    help="streamline seed line 'x,y0,y1,z' (default: 200 m upstream of the domain centre)")
    ap.add_argument("--center", default="0,0", help="'x,y' centre of the plan views (default: model origin)")
    ap.add_argument("--half-width", type=float, default=400.0, help="half width of the plan views [m]")
    ap.add_argument("--screenshots", default=None, help="directory for PNG screenshots (pvbatch)")
    a = sys.argv[1:] if argv is None else argv
    if "--" in a:
        a = a[a.index("--") + 1:]
    return ap.parse_args(a)


def main(argv=None):
    args = parse(argv)
    cd = os.path.join(os.path.abspath(args.case), "system", "controlDict")

    def reader(regions):
        r = OpenFOAMReader(FileName=cd)
        r.MeshRegions = regions
        r.CellArrays = ["U", "p", "k", "epsilon", "nut"]
        r.UpdatePipelineInformation()
        return r

    vol = reader(["internalMesh"])
    tv = vol.TimestepValues
    t_last = (list(tv)[-1] if hasattr(tv, "__len__") and len(tv) else float(tv or 0.0))
    from paraview.simple import GetAnimationScene
    scene = GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    scene.AnimationTime = t_last
    vol.UpdatePipeline(t_last)
    view = GetActiveViewOrCreate("RenderView")
    view.ViewTime = t_last
    b = vol.GetDataInformation().GetBounds()
    cx, cy = 0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])
    z0 = b[4]
    lut = GetColorTransferFunction("U")
    lut.VectorMode = "Magnitude"
    for preset in ("Viridis (matplotlib)", "Viridis", "viridis"):
        try:
            lut.ApplyPreset(preset, True)
            break
        except RuntimeError:
            continue
    shots = []
    patches = {}

    def patch(name):
        if name not in patches:
            patches[name] = reader([f"patch/{name}"])
        return patches[name]

    # 1 buildings + domain outline
    bld = patch("buildings")
    out = Outline(Input=vol)
    db = Show(bld, view)
    ColorBy(db, None)
    db.AmbientColor = db.DiffuseColor = [0.75, 0.75, 0.75]
    s1 = [db, Show(out, view)]
    shots.append(("1_buildings_domain", s1))
    # 2 mesh on the evaluation plane
    sl = Slice(Input=vol)
    sl.SliceType = "Plane"
    sl.SliceType.Origin = [cx, cy, z0 + args.z]
    sl.SliceType.Normal = [0, 0, 1]
    d2 = Show(sl, view)
    d2.SetRepresentationType("Surface With Edges")
    ColorBy(d2, None)
    shots.append(("2_mesh_plane", [d2]))
    # 3 vertical sections through points of interest
    s3 = []
    for k, poi in enumerate(args.poi):
        x, y = (float(v) for v in poi.split(","))
        vs = Slice(Input=vol)
        vs.SliceType = "Plane"
        vs.SliceType.Origin = [x, y, z0]
        vs.SliceType.Normal = [0, 1, 0]
        d = Show(vs, view)
        d.SetRepresentationType("Surface With Edges")
        ColorBy(d, None)
        s3.append(d)
    if s3:
        shots.append(("3_mesh_sections", s3))
    # 4 |U| at the evaluation height (own slice: the mesh-plane display keeps its edges)
    sl4 = Slice(Input=vol)
    sl4.SliceType = "Plane"
    sl4.SliceType.Origin = [cx, cy, z0 + args.z]
    sl4.SliceType.Normal = [0, 0, 1]
    d4 = Show(sl4, view)
    ColorBy(d4, ("CELLS", "U", "Magnitude"))
    d4.SetScalarBarVisibility(view, True)
    shots.append(("4_speed_plane", [d4, db]))
    # 5 streamlines
    if args.seed:
        sx, y0, y1, sz = (float(v) for v in args.seed.split(","))
    else:
        px, py = (float(v) for v in args.center.split(","))
        sx, y0, y1, sz = px - args.half_width, py - args.half_width, py + args.half_width, z0 + args.z
    line = Line(Point1=[sx, y0, sz], Point2=[sx, y1, sz], Resolution=60)
    st = StreamTracerWithCustomSource(Input=CellDatatoPointData(Input=vol), SeedSource=line)
    st.Vectors = ["POINTS", "U"]
    st.MaximumStreamlineLength = b[1] - b[0]
    d5 = Show(st, view)
    ColorBy(d5, ("POINTS", "U", "Magnitude"))
    shots.append(("5_streamlines", [d5, db]))
    # 6 boundaries
    s6 = []
    for pn in ("inlet", "outlet", "sides", "top"):
        d = Show(patch(pn), view)
        ColorBy(d, ("CELLS", "U", "Magnitude"))
        d.Opacity = 0.6
        s6.append(d)
    shots.append(("6_boundaries", s6 + [db]))

    # same |U| range as the maps (after the arrays are attached, otherwise ParaView rescales)
    lut.RescaleTransferFunction(0.0, args.vmax)
    lut.AutomaticRescaleRangeMode = "Never"
    for r in (d4, d5, *s6):
        r.SetScalarBarVisibility(view, True)
    if args.screenshots:
        os.makedirs(args.screenshots, exist_ok=True)
        for name, reps in shots:
            for src in view.Representations:
                src.Visibility = 0
            for r in reps:
                r.Visibility = 1
            ResetCamera(view)
            if name in ("2_mesh_plane", "4_speed_plane", "5_streamlines"):
                px, py = (float(v) for v in args.center.split(","))
                view.CameraPosition = [px, py, z0 + 3000.0]
                view.CameraFocalPoint = [px, py, z0]
                view.CameraViewUp = [0, 1, 0]
                view.CameraParallelProjection = 1
                view.CameraParallelScale = args.half_width
            elif name == "3_mesh_sections" and args.poi:
                x, y = (float(v) for v in args.poi[0].split(","))
                view.CameraParallelProjection = 1
                view.CameraPosition = [x, y - 500.0, z0 + 30.0]
                view.CameraFocalPoint = [x, y, z0 + 30.0]
                view.CameraViewUp = [0, 0, 1]
                view.CameraParallelScale = 60.0
            else:
                view.CameraParallelProjection = 0
                view.CameraPosition = [b[0] - 0.6 * (b[1] - b[0]), b[2] - 0.6 * (b[3] - b[2]), b[5] * 1.5]
                view.CameraFocalPoint = [cx, cy, z0]
                view.CameraViewUp = [0, 0, 1]
                ResetCamera(view)
            lut.RescaleTransferFunction(0.0, args.vmax)
            Render(view)
            SaveScreenshot(os.path.join(args.screenshots, f"{name}.png"), view, ImageResolution=[1600, 1000])
    else:
        Render(view)


if __name__ == "__main__":
    main()
