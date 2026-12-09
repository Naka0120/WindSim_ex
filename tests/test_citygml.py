"""CityGML LOD1 reader, PLATEAU member selection and area refinement."""

import io
import zipfile

import numpy as np
import pytest
from shapely.geometry import Polygon, box

from windhazard.config import AreaRefinement, CityGMLOptions
from windhazard.geometry.citygml import extrude, load_site, parse_file
from windhazard.geometry.validate import validate_site

LAT0, LON0 = 34.6654, 135.4323
M_LAT, M_LON = 1 / 111000.0, 1 / 91500.0  # rough metres -> degrees (test only)


def _ring(xy, z):
    return " ".join(f"{LAT0 + y * M_LAT:.10f} {LON0 + x * M_LON:.10f} {z}" for x, y in xy)


def _prism(gid, xy, z0, z1, mh=None, hole=None):
    closed = [*xy, xy[0]]
    faces = [f"<gml:surfaceMember><gml:Polygon><gml:exterior><gml:LinearRing><gml:posList>"
             f"{_ring(closed, z0)}</gml:posList></gml:LinearRing></gml:exterior>"
             + (f"<gml:interior><gml:LinearRing><gml:posList>{_ring([*hole, hole[0]], z0)}"
                f"</gml:posList></gml:LinearRing></gml:interior>" if hole else "")
             + "</gml:Polygon></gml:surfaceMember>"]
    faces.append(f"<gml:surfaceMember><gml:Polygon><gml:exterior><gml:LinearRing><gml:posList>"
                 f"{_ring(closed, z1)}</gml:posList></gml:LinearRing></gml:exterior></gml:Polygon></gml:surfaceMember>")
    mh_xml = f'<bldg:measuredHeight uom="m">{mh}</bldg:measuredHeight>' if mh else ""
    return (f'<core:cityObjectMember><bldg:Building gml:id="{gid}"><bldg:class>3001</bldg:class>{mh_xml}'
            f"<bldg:lod1Solid><gml:Solid><gml:exterior><gml:CompositeSurface>{''.join(faces)}"
            f"</gml:CompositeSurface></gml:exterior></gml:Solid></bldg:lod1Solid></bldg:Building></core:cityObjectMember>")


def _gml(*bldgs):
    return ('<?xml version="1.0" encoding="UTF-8"?><core:CityModel xmlns:core="http://www.opengis.net/citygml/2.0" '
            'xmlns:bldg="http://www.opengis.net/citygml/building/2.0" xmlns:gml="http://www.opengis.net/gml">'
            + "".join(bldgs) + "</core:CityModel>")


def _to_local(lon, lat):
    return (np.asarray(lon) - LON0) / M_LON, (np.asarray(lat) - LAT0) / M_LAT


@pytest.fixture
def gml_file(tmp_path):
    sq = [(0, 0), (20, 0), (20, 10), (0, 10)]
    p = tmp_path / "53000000_bldg_6697_op.gml"
    p.write_text(_gml(
        _prism("b1", sq, 1.5, 21.5, mh=20.0),
        _prism("b2", [(30, 0), (50, 0), (50, 20), (30, 20)], -0.5, 2.5,
               hole=[(35, 5), (35, 15), (45, 15), (45, 5)]),          # courtyard, no measuredHeight
        _prism("far", [(900, 0), (910, 0), (910, 10), (900, 10)], 0.0, 9.0),
    ))
    return p


def test_parse_lod1(gml_file):
    raws = {r.gml_id: r for r in parse_file(gml_file)}
    assert set(raws) == {"b1", "b2", "far"}
    b1 = raws["b1"]
    assert (b1.z_min, b1.z_max, b1.measured_height) == (1.5, 21.5, 20.0)
    assert len(b1.footprint_lonlat) == 1 and not b1.problems
    assert len(raws["b2"].footprint_lonlat[0].interiors) == 1


def test_load_site_heights_clip_and_validity(gml_file):
    site, st = load_site([gml_file], _to_local, box(-100, -100, 100, 100), CityGMLOptions(), "test")
    names = {b.name: b for b in site.buildings}
    assert set(names) == {"b1", "b2"} and st["excluded"] == {"outside data extent": 1}
    assert names["b1"].height == pytest.approx(20.0)            # height above own base, not TP
    assert names["b1"].footprint.area == pytest.approx(200.0, rel=1e-6)
    assert names["b2"].footprint.area == pytest.approx(400.0 - 100.0, rel=1e-6)
    for b in site.buildings:
        assert b.mesh.is_watertight and b.mesh.volume > 0
        assert b.mesh.bounds[0][2] < 0                            # buried below ground
    assert names["b1"].mesh.volume == pytest.approx(200.0 * 21.0, rel=1e-6)
    assert validate_site(site, 400).ok
    assert st["base_elevation_tp_m"]["min"] == -0.5


def test_min_area_filter(gml_file):
    site, st = load_site([gml_file], _to_local, box(-100, -100, 100, 100),
                         CityGMLOptions(min_footprint_area_m2=250.0), "test")
    assert [b.name for b in site.buildings] == ["b2"] and sum(st["excluded"].values()) == 2


def test_extrude_concave_polygon_is_closed():
    poly = Polygon([(0, 0), (10, 0), (10, 10), (5, 4), (0, 10)])
    m = extrude(poly, -1.0, 7.0)
    assert m.is_watertight and m.is_winding_consistent
    assert m.volume == pytest.approx(poly.area * 8.0)


def test_building_member_selection():
    from windhazard.data.plateau import building_members

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        for n in ("udx/bldg/51357394_bldg_6697_op.gml", "udx/bldg/51357395_bldg_6697_op.gml",
                  "udx/dem/51357394_dem_6697_op.gml", "udx/bldg/51357394_bldg_6697_appearance/x.jpg"):
            z.writestr(n, b"x")
    got = building_members(zipfile.ZipFile(buf), ["51357394", "52350305"])
    assert [i.filename for i in got["51357394"]] == ["udx/bldg/51357394_bldg_6697_op.gml"]
    assert got["52350305"] == []


def test_area_refinement_box_rotates_with_direction():
    from windhazard.cfd.domain import _area_boxes
    from windhazard.config import load_config
    from pathlib import Path

    cfg = load_config(Path(__file__).resolve().parents[1] / "config" / "minimal_box.yaml")
    cfg.mesh.area_refinements = [AreaRefinement(name="ev", area="evaluation_area", margin_m=10, z_max=30, level=2)]
    ea = box(0, 0, 100, 50)
    (b,) = _area_boxes(cfg, 0.0, 0.0, ea, None)
    assert b.min == pytest.approx((-10, -10, -1)) and b.max == pytest.approx((110, 60, 30))
    (b90,) = _area_boxes(cfg, np.pi / 2, 0.0, ea, None)   # rotated 90 deg: extents swap
    assert b90.max[0] - b90.min[0] == pytest.approx(70) and b90.max[1] - b90.min[1] == pytest.approx(120)


def test_gap_regions_cover_narrow_gaps_only():
    from windhazard.cfd.domain import gap_regions
    from windhazard.config import GapRefinement
    from windhazard.geometry.model import Building, SiteModel

    def bld(name, poly, h):
        return Building(name, extrude(poly, -1.0, h), poly, h, "test")

    a = bld("a", box(0, 0, 20, 20), 50.0)
    b = bld("b", box(24, 0, 44, 20), 30.0)      # 4 m gap to a
    c = bld("c", box(100, 0, 120, 20), 10.0)    # far away
    mesh, st = gap_regions(SiteModel([a, b, c]), GapRefinement(max_gap_m=8, level=4, margin_m=1, height_margin_m=4))
    assert st["n_gaps"] == 1 and st["n_regions"] == 1
    assert mesh.is_watertight and mesh.volume > 0
    assert mesh.bounds[1][2] == pytest.approx(34.0)            # lower roof + margin
    assert mesh.contains([[22.0, 10.0, 10.0]])[0]               # inside the gap
    assert not mesh.contains([[110.0, 10.0, 5.0]])[0]


def test_notch_regions_detect_only_narrow_notches_and_merge_with_gaps():
    from windhazard.cfd.domain import narrow_space_regions, notch_polygons
    from windhazard.config import GapRefinement, NotchRefinement
    from windhazard.geometry.model import Building, SiteModel

    def bld(name, poly, h):
        return Building(name, extrude(poly, -1.0, h), poly, h, "test")

    # 40x30 m block with a 4 m wide x 10 m deep notch and a 12 m wide x 10 m deep notch
    u = box(0, 0, 40, 30).difference(box(8, 20, 12, 30)).difference(box(22, 20, 34, 30))
    a = bld("a", u, 60.0)
    far = bld("far", box(200, 0, 220, 20), 10.0)
    opts = NotchRefinement(max_width_m=8.0, level=4, margin_m=1.0, height_margin_m=4.0)
    regs, notches = notch_polygons(SiteModel([a, far]), opts)
    assert len(notches) == 1
    n = notches[0]
    assert n.area == pytest.approx(40.0, rel=0.05)              # the 4 m x 10 m notch only
    assert n.within(box(8, 20, 12, 30).buffer(1e-6))
    assert regs[0][1] == pytest.approx(64.0)                     # roof + height margin

    # a second building next to the notch mouth: the 3 m gap is the gap refinement's job and
    # must not be counted as a notch. Gap and notch surfaces stay separate (the low gap region
    # is not raised to the 60 m roof).
    b = bld("b", box(0, 33, 40, 50), 20.0)
    site = SiteModel([a, b, far])
    _, notches2 = notch_polygons(site, opts)
    assert all(p.intersection(box(0, 30, 40, 33)).area < 1e-6 for p in notches2)
    surfaces, gst, nst = narrow_space_regions(site, GapRefinement(max_gap_m=8, level=4), opts)
    assert [(s[0], s[1]) for s in surfaces] == [("gaps", 4), ("notches", 4)]
    assert gst["n_gaps"] == 1 and nst["n_notches"] == 1
    gaps, notch = surfaces[0][2], surfaces[1][2]
    assert gaps.is_watertight and notch.is_watertight
    assert gaps.bounds[1][2] == pytest.approx(24.0)              # gap: lower roof (20) + 4, not raised
    assert notch.contains([[10.0, 25.0, 30.0]])[0]               # inside the notch, above the gap roof
    assert not notch.contains([[28.0, 21.0, 5.0]])[0]            # the wide notch is not refined
    assert not gaps.contains([[28.0, 21.0, 5.0]])[0]
    # a notch fully covered by a higher-reaching gap region of the same level is dropped
    c = bld("c", box(0, 33, 40, 50), 80.0)
    s3, _, nst3 = narrow_space_regions(SiteModel([a, c, far]), GapRefinement(max_gap_m=8, level=4, margin_m=8),
                                       NotchRefinement(max_width_m=8, level=4, margin_m=1))
    assert nst3["n_regions_fully_inside_gap_regions"] == 1 and [s[0] for s in s3] == ["gaps"]
    # disabled / different level
    assert narrow_space_regions(site, None, NotchRefinement(enabled=False))[0] == []
    s2, _, _ = narrow_space_regions(site, GapRefinement(max_gap_m=8, level=4),
                                    NotchRefinement(max_width_m=8, level=5, margin_m=1))
    assert sorted((s[0], s[1]) for s in s2) == [("gaps", 4), ("notches", 5)]
