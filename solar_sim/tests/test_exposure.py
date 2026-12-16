import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from create_stress_maps import comfort_proxy, exposure, wind_from_image


def test_winter_and_summer_exposure_opposing_conditions():
    wind = np.array([10.0, 0.0, 5.0])
    sunlight = np.array([0.0, 1.0, 0.5])
    np.testing.assert_allclose(exposure(wind, sunlight, "winter"), [1, 0, 0.5])
    np.testing.assert_allclose(exposure(wind, sunlight, "summer"), [0, 1, 0.5])


def test_exposure_clips_normalization_and_rejects_unknown_season():
    assert exposure(np.array([20.0]), np.array([-1.0]), "winter")[0] == 1.0
    with pytest.raises(ValueError):
        exposure(np.array([1.0]), np.array([0.5]), "spring")


def test_comfort_proxy_reverses_exposure_in_both_seasons():
    wind = np.array([10.0, 0.0, 5.0])
    sunlight = np.array([0.0, 1.0, 0.5])
    np.testing.assert_allclose(comfort_proxy(wind, sunlight, "winter"), [0, 1, 0.5])
    np.testing.assert_allclose(comfort_proxy(wind, sunlight, "summer"), [1, 0, 0.5])


def test_image_wind_uses_legend_and_masks_buildings():
    image = np.zeros((1061, 1920, 3), dtype=np.uint8)
    image[700:1049, 1810] = [100, 100, 0]
    image[700, 1810] = [200, 0, 0]
    image[1048, 1810] = [0, 0, 200]
    image[292:734, 675:1099] = [0, 0, 200]
    image[292:513, 675:887] = [200, 0, 0]
    image[513:734, 887:1099] = [98, 93, 90]
    result = wind_from_image(image, (2, 2))
    assert result[0, 0] == pytest.approx(30)
    assert result[0, 1] == pytest.approx(0)
    assert np.isnan(result[1, 1])
