import math
from pathlib import Path

import numpy as np
import pytest
import rasterio
from shapely.geometry import box

from windhazard.cfd.abl import local_to_cfd_angle, rotate_xy
from windhazard.config import load_config
from windhazard.postprocessing import EvalGrid, max_over_directions, read_raw_surface, to_grid
from windhazard.region import LocalFrame
from windhazard.visualization import write_csv, write_geotiff, write_png

ROOT = Path(__file__).resolve().parents[1]


def _synthetic_plane(phi, field):
    """Scattered samples in the CFD frame of a known local-frame velocity field."""
    rng = np.random.default_rng(0)
    xl = rng.uniform(-60, 60, 6000)
    yl = rng.uniform(-60, 60, 6000)
    keep = ~((np.abs(xl) < 10) & (np.abs(yl) < 10))  # building interior has no samples
    xl, yl = xl[keep], yl[keep]
    uxl, uyl = field(xl, yl)
    xc, yc = rotate_xy(xl, yl, phi)
    uxc, uyc = rotate_xy(uxl, uyl, phi)
    return {"x": xc, "y": yc, "z": np.full_like(xc, 1.5), "U_x": uxc, "U_y": uyc, "U_z": np.zeros_like(xc)}


@pytest.mark.parametrize("direction", [270, 0, 135])
def test_to_grid_rotates_back_and_masks(direction):
    phi = local_to_cfd_angle(direction)
    cols = _synthetic_plane(phi, lambda x, y: (0.1 * x + 5, 0.05 * y))
    grid = EvalGrid.from_bbox(-50, 50, -50, 50, 2.0)
    sf = to_grid(cols, phi, grid, [box(-10, -10, 10, 10)])
    X, Y = grid.centers()
    ok = ~np.isnan(sf.speed)
    np.testing.assert_allclose(sf.ux[ok], 0.1 * X[ok] + 5, atol=1e-6)
    np.testing.assert_allclose(sf.uy[ok], 0.05 * Y[ok], atol=1e-6)
    assert np.all(np.isnan(sf.speed[sf.mask_building]))
    assert sf.mask_building.sum() == 100  # 20x20 m / (2 m)^2


def test_read_raw_surface_foundation_layout(tmp_path):
    d = tmp_path / "500"
    d.mkdir()
    (d / "evalPlane.xy").write_text(
        "#  point_x point_y point_z U_x U_y U_z k\n 0 0 1.5 1 2 3 0.5\n 1 0 1.5 4 5 6 0.6\n")
    cols = read_raw_surface(d)
    assert cols["U_y"].tolist() == [2, 5] and cols["k"].tolist() == [0.5, 0.6]


def test_read_raw_surface_esi_layout(tmp_path):
    d = tmp_path / "500"
    d.mkdir()
    (d / "U_evalPlane.raw").write_text("#  x  y  z  U_x  U_y  U_z\n0 0 1.5 1 2 3\n1 0 1.5 4 5 6\n")
    (d / "k_evalPlane.raw").write_text("#  x  y  z  k\n0 0 1.5 0.5\n1 0 1.5 0.6\n")
    cols = read_raw_surface(d)
    assert cols["U_x"].tolist() == [1, 4] and cols["k"].tolist() == [0.5, 0.6]


def test_max_over_directions():
    a = np.array([[1.0, np.nan], [3.0, np.nan]])
    b = np.array([[2.0, 5.0], [1.0, np.nan]])
    vmax, dirs = max_over_directions([a, b], [270, 0])
    np.testing.assert_array_equal(vmax[0], [2.0, 5.0])
    assert vmax[1, 0] == 3.0 and math.isnan(vmax[1, 1])
    assert dirs[0, 0] == 0 and dirs[1, 0] == 270 and math.isnan(dirs[1, 1])
    with pytest.raises(ValueError):
        max_over_directions([a, np.zeros((3, 3))], [0, 90])


def test_outputs_georeferenced(tmp_path):
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    frame = LocalFrame.from_config(cfg)
    assert frame.crs.to_epsg() == 32653  # WGS84 / UTM 53N for lon 135.4
    grid = EvalGrid.from_bbox(-20, 20, -10, 10, 1.0)
    X, Y = grid.centers()
    speed = np.hypot(X, Y)
    tif = tmp_path / "v.tif"
    write_geotiff(tif, grid, speed, frame, {"units": "m/s"})
    with rasterio.open(tif) as src:
        arr = src.read(1)
        assert src.crs.to_epsg() == 32653
        # north-west corner pixel = local (xmin+0.5, ymax-0.5)
        assert arr[0, 0] == pytest.approx(math.hypot(-19.5, 9.5), rel=1e-6)
        e, n = src.xy(0, 0)
        assert e == pytest.approx(frame.origin_e - 19.5) and n == pytest.approx(frame.origin_n + 9.5)
        assert src.tags()["units"] == "m/s"
    # origin pixel maps back to the configured lat/lon
    lon, lat = frame.local_to_lonlat(0.0, 0.0)
    assert (lat, lon) == pytest.approx((34.6654, 135.4323), abs=1e-9)
    write_csv(tmp_path / "v.csv", grid, {"V": speed}, frame)
    header = (tmp_path / "v.csv").read_text().splitlines()[0]
    assert header == "x_local_m,y_local_m,easting_m,northing_m,lon,lat,V"
    write_png(tmp_path / "v.png", grid, speed, [box(-2, -2, 2, 2)], title="t", uref=20, zref=10,
              eval_h=1.5, direction=270)
    assert (tmp_path / "v.png").stat().st_size > 10_000


def test_speed_std_from_prime2mean():
    from windhazard.postprocessing.sample import speed_std_from_prime2mean
    cols = {"UMean_x": np.array([10.0, 0.0]), "UMean_y": np.array([0.0, 5.0]), "UMean_z": np.zeros(2),
            "UPrime2Mean_xx": np.array([4.0, 1.0]), "UPrime2Mean_yy": np.array([1.0, 9.0]),
            "UPrime2Mean_zz": np.zeros(2), "UPrime2Mean_xy": np.zeros(2),
            "UPrime2Mean_xz": np.zeros(2), "UPrime2Mean_yz": np.zeros(2)}
    # variance along the mean direction: x for point 0 (4 -> 2), y for point 1 (9 -> 3)
    np.testing.assert_allclose(speed_std_from_prime2mean(cols, "UMean", "UPrime2Mean"), [2.0, 3.0])


def test_geotiff_extra_bands(tmp_path):
    cfg = load_config(ROOT / "config" / "minimal_box.yaml")
    frame = LocalFrame.from_config(cfg)
    grid = EvalGrid.from_bbox(0, 4, 0, 2, 1.0)
    speed = np.ones((2, 4))
    flag = np.array([[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0]])  # row 0 = south
    write_geotiff(tmp_path / "m.tif", grid, speed, frame, {}, extra_bands={"sigma": speed * 0.3,
                                                                           "flag": flag})
    with rasterio.open(tmp_path / "m.tif") as src:
        assert src.count == 3 and src.descriptions == ("mean_wind_speed_m_s", "sigma", "flag")
        assert src.read(3)[1, 1] == 1.0   # south row is the last raster row


def test_png_with_hatch(tmp_path):
    grid = EvalGrid.from_bbox(-20, 20, -10, 10, 1.0)
    X, Y = grid.centers()
    write_png(tmp_path / "h.png", grid, np.hypot(X, Y), [], title="t", uref=20, zref=10, eval_h=1.5,
              direction=270, hatch_mask=X > 5, hatch_label="low confidence")
    assert (tmp_path / "h.png").stat().st_size > 10_000


def _write_snap(base, t, pts, U):
    d = base / str(t)
    d.mkdir(parents=True)
    rows = "\n".join(" ".join(f"{v:.9g}" for v in (*p, *u)) for p, u in zip(pts, U))
    (d / "evalPlane.xy").write_text("#  point_x point_y point_z U_x U_y U_z\n" + rows + "\n")


def test_snapshot_speed_stats_mean_std_halves(tmp_path):
    from windhazard.postprocessing.snapshots import snapshot_speed_stats

    pts = [(0, 0, 1.5), (1, 0, 1.5)]
    # point 0: speed 3,4,5,6 (U along x); point 1: constant speed 5 with rotating direction
    for i, t in enumerate((2050, 2100, 2150, 2200)):
        a = 0.3 * i
        _write_snap(tmp_path, t, pts, [(3 + i, 0, 0), (5 * math.cos(a), 5 * math.sin(a), 0)])
    _write_snap(tmp_path, 2000, pts, [(100, 0, 0), (100, 0, 0)])   # outside the range: ignored
    st = snapshot_speed_stats(tmp_path, 2001, 3000)
    assert st.times == [2050, 2100, 2150, 2200] and st.split_time == 2100
    np.testing.assert_allclose(st.v_mean, [4.5, 5.0])           # mean of |U|, not |mean U|
    np.testing.assert_allclose(st.v_std, [np.std([3, 4, 5, 6]), 0.0], atol=1e-7)
    np.testing.assert_allclose(st.v_mean_first, [3.5, 5.0])
    np.testing.assert_allclose(st.v_mean_second, [5.5, 5.0])
    assert np.hypot(st.cols["U_x"][1], st.cols["U_y"][1]) < 5.0  # mean vector is shorter


def test_snapshot_speed_stats_rejects_changed_points(tmp_path):
    from windhazard.postprocessing.sample import SampleError
    from windhazard.postprocessing.snapshots import snapshot_speed_stats

    for t, x in ((10, 0), (20, 0), (30, 0), (40, 1)):
        _write_snap(tmp_path, t, [(x, 0, 1.5)], [(1, 0, 0)])
    with pytest.raises(SampleError):
        snapshot_speed_stats(tmp_path, 0, 100)


def test_subsample_std_ratio():
    from windhazard.postprocessing.snapshots import subsample_std_ratio

    it = np.arange(1000)
    s = np.column_stack([np.sin(2 * np.pi * it / 50), np.sin(2 * np.pi * it / 400)])  # period 50 vs 400
    r = subsample_std_ratio(s, 50)
    assert r[0] < 1e-6          # sampling every 50 hits the same phase: spread invisible
    assert 0.8 < r[1] < 1.2     # long period is captured
