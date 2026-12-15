"""Test the November i pixels on frozen paths, stationary controls and planted sources."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

warnings.simplefilter('ignore', FITSFixedWarning)
HERE = Path(__file__).resolve().parent
SCALE = .262
AXIS = np.arange(-60, 61)
Y, X = np.meshgrid(AXIS, AXIS, indexing='ij')
GRID = np.stack([X, Y], axis=-1)
DISTANCE = np.hypot(X, Y)
RING = (DISTANCE > 20) & (DISTANCE < 50)
ANGLE = np.arange(12) * np.pi / 6
PLANTS = 37 * np.column_stack([np.cos(ANGLE), np.sin(ANGLE)])
LEVELS = np.array([23.5, 24.0, 24.2, 24.5, 24.9, 25.2])


def matched(image, width):
    broad = 4 * width
    normalization = 4 * np.pi / (1 / width**2 - 2 / (width**2 + broad**2))
    return (gaussian_filter(image, width) - gaussian_filter(image, broad)) * normalization


def cut(image, wcs, coord):
    ra, dec = coord
    world = [ra, dec] + GRID * SCALE / (3600 * np.array([np.cos(np.deg2rad(dec)), 1]))
    px, py = wcs.all_world2pix(world.reshape(-1, 2), 0, quiet=True).T
    pix = (px.reshape(X.shape), py.reshape(Y.shape))
    if not (2 < px.min() < px.max() < image.shape[1] - 2 and 2 < py.min() < py.max() < image.shape[0] - 2):
        return None
    im = map_coordinates(image, pix[::-1], order=1)
    usable = np.isfinite(im)
    if usable.mean() < .99:
        return None
    return np.where(usable, im - np.nanmedian(im), 0.)


def clipped_noise(z):
    b = np.median(z[RING])
    return b, 1.4826 * np.median(abs(z[RING] - b))


def sample_at(im, xy):
    return map_coordinates(im, (xy[..., ::-1] + 60).T, order=1)


def measurements(im, width, zero, delta):
    z = matched(im, width)
    background, noise = clipped_noise(z)
    if not np.isfinite(noise) or noise <= 0:
        return None
    response = z - background
    origin = response[60, 60]
    fixed = float(sample_at(response, delta[None, :])[0])
    ys, xs = np.unravel_index(np.argmax(np.where(DISTANCE <= 4, response, -np.inf)), response.shape)
    flux_scale = 10**(.4 * (30 - zero))
    blank = sample_at(response, PLANTS)
    gaussian = np.exp(-DISTANCE**2 / (2 * width**2)) / (2 * np.pi * width**2)
    unit_flux = matched(gaussian, width)[60, 60]
    added = 10**(.4 * (zero - LEVELS))[:, None] * unit_flux
    return dict(flux=float(origin * flux_scale), fixed_flux=fixed * flux_scale,
                noise=float(noise * flux_scale),
                offsets=(blank * flux_scale).tolist(), peak_xy=[int(xs-60), int(ys-60)],
                peak_score=float(response[ys, xs]/noise),
                plants_flux=((blank[None, :] + added) * flux_scale).tolist())


def stack(rows):
    n = np.asarray([m['noise'] for m in rows])
    weights = n**-2
    total = weights.sum()
    combine = lambda key: np.tensordot(weights, [m[key] for m in rows], axes=1) / np.sqrt(total)
    control = combine('offsets')
    counts = np.sum(combine('plants_flux') > 5, axis=-1).tolist()
    return dict(n=len(rows), score=float(combine('flux')), fixed_score=float(combine('fixed_flux')),
                mag5=float(30 - 2.5 * np.log10(5 / np.sqrt(total))),
                offsets=control.tolist(), injected_5_sigma_counts=counts)
