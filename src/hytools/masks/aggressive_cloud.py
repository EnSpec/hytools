import re

import numpy as np
from scipy.ndimage import distance_transform_edt


DEFAULTS = {
    'cloud_vis': 0.16, 'cloud_min_rgb': 0.09,
    'neutral_vis': 0.10, 'neutral_cv': 0.35, 'neutral_nir': 0.10,
    'haze_blue': 0.045, 'haze_blue_excess': 0.025,
    'haze_nir': 0.10, 'haze_ndvi_min': 0.15,
    'fringe_excess': 0.020, 'fringe_min_rb': 0.040,
    'spectral_min': -0.02, 'spectral_max': 1.20, 'buffer_m': 60.0,
}


def _spacing(hy_obj, override):
    if override is None:
        wkt = str(hy_obj.projection)
        if not (('PROJCS[' in wkt or 'PROJCRS[' in wkt)
                and re.search(r'(?:lengthunit|unit)\["met(?:re|er)",\s*1(?:\.0*)?(?:,|\])', wkt, re.I)):
            raise ValueError('Provide pixel_size_m for grids without projected metre coordinates')
        transform = np.asarray(hy_obj.transform, dtype=float)
        if transform.shape != (6,) or not np.isfinite(transform).all():
            raise ValueError('Invalid geotransform')
        column, row = transform[[1, 4]], transform[[2, 5]]
        if not np.isclose(np.dot(column, row), 0, atol=1e-8):
            raise ValueError('Reproject sheared grids before buffering')
        spacing = np.array([np.linalg.norm(row), np.linalg.norm(column)])
    else:
        spacing = np.asarray(override, dtype=float)
        if spacing.ndim == 0:
            spacing = np.repeat(spacing, 2)
    if spacing.shape != (2,) or not np.isfinite(spacing).all() or (spacing <= 0).any():
        raise ValueError('pixel_size_m must be a positive scalar or [row_spacing, column_spacing]')
    return spacing


def aggressive_cloud(hy_obj, args):
    options = dict(args)
    for option in ('include_zhai_cloud', 'include_shadow'):
        if options.pop(option, False) is not False:
            raise ValueError(f'{option} must be false for the index-based mask')
    spacing_override = options.pop('pixel_size_m', None)
    unknown = options.keys() - DEFAULTS.keys()
    if unknown:
        raise ValueError(f'Unknown aggressive_cloud options: {sorted(unknown)}')
    thresholds = {**DEFAULTS, **options}
    if not all(np.isfinite(v) for v in thresholds.values()) or thresholds['buffer_m'] < 0:
        raise ValueError('Thresholds must be finite and buffer_m must be nonnegative')

    valid = np.array(hy_obj.mask['no_data'], dtype=bool, copy=True)
    wavelengths = np.asarray(hy_obj.wavelengths)
    bands = []
    for target in (440, 550, 660, 850):
        if not np.any(np.abs(wavelengths - target) <= 15):
            raise ValueError(f'Required reflectance band near {target} nm is missing')
        band = np.asarray(hy_obj.get_wave(target), dtype=np.float32)
        if band.shape != valid.shape:
            raise ValueError('Band and mask dimensions differ')
        valid &= np.isfinite(band) & (band > -9990)
        if hy_obj.no_data is not None:
            valid &= band != hy_obj.no_data
        bands.append(band)
    if not valid.any():
        return valid

    blue, green, red, nir = bands
    with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
        mean = (blue + green + red) / 3
        sd = np.sqrt(((blue - mean)**2 + (green - mean)**2 + (red - mean)**2) / 3)
        cv = np.where(mean > 0, sd / mean, np.inf)
        ndvi = np.where(nir + red > 0, (nir - red) / (nir + red), np.nan)
        bright = ((mean > thresholds['cloud_vis'])
                  & (np.minimum.reduce([blue, green, red]) > thresholds['cloud_min_rgb']))
        flat = ((cv < thresholds['neutral_cv']) & (mean > thresholds['neutral_vis'])
                & (nir > thresholds['neutral_nir']))
        haze = ((blue > thresholds['haze_blue']) & (blue - 0.5 * red > thresholds['haze_blue_excess'])
                & (nir > thresholds['haze_nir']) & (ndvi > thresholds['haze_ndvi_min']))
        red_blue_min = np.minimum(red, blue)
        fringe = ((red_blue_min - green > thresholds['fringe_excess'])
                  & (red_blue_min > thresholds['fringe_min_rb']))
        anomaly = ((np.minimum.reduce(bands) < thresholds['spectral_min'])
                   | (np.maximum.reduce(bands) > thresholds['spectral_max']))

    seeds = valid & ~anomaly & (bright | flat | haze | fringe)
    excluded = seeds | anomaly
    if thresholds['buffer_m'] > 0 and seeds.any():
        spacing = _spacing(hy_obj, spacing_override)
        excluded |= distance_transform_edt(~seeds, sampling=spacing) <= thresholds['buffer_m']
    return valid & ~excluded
