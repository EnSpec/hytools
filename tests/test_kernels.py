import numpy as np
import pytest

from hytools.brdf.kernels import calc_volume_kernel


@pytest.mark.parametrize("kernel", ["ross_thick", "ross_thin", "roujean"])
def test_volume_kernel_is_zero_at_nadir(kernel):
    assert calc_volume_kernel(0.0, 0.0, 0.0, 0.0, kernel) == pytest.approx(0.0, abs=1e-12)


def test_roujean_matches_roujean_1992():
    solar_az, solar_zn = 0.0, np.radians(40)
    sensor_az, sensor_zn = np.radians(90), np.radians(20)
    phase = np.arccos(np.cos(solar_zn)*np.cos(sensor_zn) + np.sin(solar_zn)*np.sin(sensor_zn)*np.cos(sensor_az - solar_az))
    expected = (4/(3*np.pi)) * ((np.pi/2 - phase)*np.cos(phase) + np.sin(phase)) / (np.cos(solar_zn) + np.cos(sensor_zn)) - 1/3
    assert calc_volume_kernel(solar_az, solar_zn, sensor_az, sensor_zn, "roujean") == pytest.approx(expected)
