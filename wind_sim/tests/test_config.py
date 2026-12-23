from pathlib import Path

import pytest

from windhazard.config import ConfigError, deep_merge, load_config, resolve_auto

ROOT = Path(__file__).resolve().parents[1]


def test_deep_merge_replaces_lists_and_merges_dicts():
    base = {"a": {"b": 1, "c": [1, 2]}, "d": 1}
    out = deep_merge(base, {"a": {"c": [9]}, "e": 2})
    assert out == {"a": {"b": 1, "c": [9]}, "d": 1, "e": 2}
    assert base["a"]["c"] == [1, 2]


def test_minimal_box_inherits_default():
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    assert cfg.wind.wind_directions == [270]
    assert cfg.wind.reference_wind_speed == 20.0          # from default
    assert cfg.turbulence.kappa == 0.41                    # from default
    assert cfg.mesh.base_cell_size == 4.0                  # overridden
    assert len(cfg.source_files) == 2
    resolve_auto(cfg)


def test_usj_config_resolves():
    cfg = load_config(ROOT / "config" / "usj.yaml")
    resolve_auto(cfg)
    assert cfg.wind.roughness_length == 0.05 and cfg.geometry.source_type == "PLATEAU"


def test_unknown_key_rejected(tmp_path):
    p = tmp_path / "bad.yaml"
    p.write_text(f"extends: {ROOT / 'config' / 'default.yaml'}\nwind:\n  refrence_wind_speed: 30\n")
    with pytest.raises(ConfigError, match="refrence_wind_speed"):
        load_config(p)


def test_circular_extends(tmp_path):
    (tmp_path / "a.yaml").write_text("extends: b.yaml\n")
    (tmp_path / "b.yaml").write_text("extends: a.yaml\n")
    with pytest.raises(ConfigError, match="circular"):
        load_config(tmp_path / "a.yaml")


def test_invalid_direction(tmp_path):
    p = tmp_path / "bad.yaml"
    p.write_text(f"extends: {ROOT / 'config' / 'default.yaml'}\nwind:\n  wind_directions: [360]\n")
    with pytest.raises(ConfigError):
        load_config(p)


def test_center_rect_area_and_meshcodes():
    from windhazard.region.area import data_extent, evaluation_area, to_lonlat
    from windhazard.region.crs import LocalFrame
    from windhazard.region.meshcode import third_mesh, third_mesh_bounds
    cfg = load_config(ROOT / "config" / "usj.yaml")
    frame = LocalFrame.from_config(cfg)
    ea = evaluation_area(cfg, frame)
    minx, miny, maxx, maxy = ea.bounds
    assert (maxx - minx, maxy - miny) == pytest.approx((600.0, 600.0))
    assert ea.centroid.x == pytest.approx(0.0, abs=1e-6) and ea.centroid.y == pytest.approx(0.0, abs=1e-6)
    de = data_extent(cfg, ea)
    assert de.bounds == pytest.approx((minx - 300, miny - 300, maxx + 300, maxy + 300))
    # widths are independent parameters
    cfg.target.target_area.width_ew_m = 1500.0
    ea2 = evaluation_area(cfg, frame)
    assert ea2.bounds[2] - ea2.bounds[0] == pytest.approx(1500.0) and ea2.bounds[3] - ea2.bounds[1] == pytest.approx(600.0)
    lon0, lat0, lon1, lat1 = to_lonlat(ea, frame).bounds
    assert lat0 < 34.6654 < lat1 and lon0 < 135.4323 < lon1
    # JIS X 0410 reference point: Tokyo Station -> 53394611
    assert third_mesh(35.681236, 139.767125) == "53394611"
    a, b, c, d = third_mesh_bounds("53394611")
    assert a <= 35.681236 < c and b <= 139.767125 < d


def test_unconfirmed_area_blocks_cfd(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text(f"extends: {ROOT / 'config' / 'minimal_box.yaml'}\ntarget:\n  target_area_confirmed: false\n")
    with pytest.raises(ConfigError, match="target_area_confirmed"):
        resolve_auto(load_config(p))


def test_geojson_area_roundtrip(tmp_path):
    from windhazard.region.area import evaluation_area, write_areas_geojson
    from windhazard.region.crs import LocalFrame
    cfg = load_config(ROOT / "config" / "usj.yaml")
    frame = LocalFrame.from_config(cfg)
    ea = evaluation_area(cfg, frame)
    gj = tmp_path / "a.geojson"
    write_areas_geojson(gj, cfg, frame, {"evaluation_area": ea})
    cfg.target.target_area = type(cfg.target.target_area)(type="geojson", path=str(gj))
    back = evaluation_area(cfg, frame)
    assert back.symmetric_difference(ea).area < 1e-3
