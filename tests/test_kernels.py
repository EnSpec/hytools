import numpy as np
import pytest

from hytools.brdf.kernels import calc_geom_kernel, calc_volume_kernel


@pytest.mark.parametrize("kernel", ["ross_thick", "ross_thin", "roujean"])
def test_volume_kernel_is_zero_at_nadir(kernel):
    assert calc_volume_kernel(0.0, 0.0, 0.0, 0.0, kernel) == pytest.approx(0.0, abs=1e-12)


def test_roujean_matches_roujean_1992():
    solar_az, solar_zn = 0.0, np.radians(40)
    sensor_az, sensor_zn = np.radians(90), np.radians(20)
    phase = np.arccos(np.cos(solar_zn)*np.cos(sensor_zn) + np.sin(solar_zn)*np.sin(sensor_zn)*np.cos(sensor_az - solar_az))
    expected = (4/(3*np.pi)) * ((np.pi/2 - phase)*np.cos(phase) + np.sin(phase)) / (np.cos(solar_zn) + np.cos(sensor_zn)) - 1/3
    assert calc_volume_kernel(solar_az, solar_zn, sensor_az, sensor_zn, "roujean") == pytest.approx(expected)


def roujean_geom_1992(relative_az, solar_zn, sensor_zn):
    """Roujean et al. 1992 eq. 2, relative azimuth between 0 and pi."""
    tan_s, tan_v = np.tan(solar_zn), np.tan(sensor_zn)
    k1 = ((np.pi - relative_az)*np.cos(relative_az) + np.sin(relative_az)) * tan_s * tan_v / (2*np.pi)
    k2 = (tan_s + tan_v + np.sqrt(tan_s**2 + tan_v**2 - 2*tan_s*tan_v*np.cos(relative_az))) / np.pi
    return k1 - k2


@pytest.mark.parametrize(
    "solar_az, sensor_az",
    [(10, 30), (30, 10), (10, 350), (350, 10), (170, 190), (190, 170)],
)
def test_roujean_geom_kernel_same_for_equal_azimuth_separation(solar_az, sensor_az):
    # The sun and the sensor are 20 degrees apart in every case
    solar_zn, sensor_zn = np.radians(40), np.radians(20)
    expected = roujean_geom_1992(np.radians(20), solar_zn, sensor_zn)
    k_geom = calc_geom_kernel(np.radians(solar_az), solar_zn, np.radians(sensor_az), sensor_zn, "roujean")
    assert k_geom == pytest.approx(expected)


def test_roujean_geom_kernel_array_of_azimuths():
    solar_zn, sensor_zn = np.radians(40), np.radians(20)
    solar_az = np.radians([0.0, 100.0, 300.0, 200.0])
    sensor_az = np.radians([90.0, 300.0, 100.0, 200.0])
    expected = roujean_geom_1992(np.radians([90.0, 160.0, 160.0, 0.0]), solar_zn, sensor_zn)
    k_geom = calc_geom_kernel(solar_az, solar_zn, sensor_az, sensor_zn, "roujean")
    assert k_geom == pytest.approx(expected)
