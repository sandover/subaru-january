"""Measure and inject r-band point sources on the exact precomputed DECam paths."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

HERE = Path(__file__).resolve().parent
PIXELS_PER_ARCSEC = 1 / .263
OFFSETS = [(0, 0)] + [(x, y) for x in range(-40, 41, 8) for y in range(-40, 41, 8)
                     if (x, y) != (0, 0)]
MAGNITUDES = [22, 22.5, 23, 23.5, 24, 24.2, 24.5, 24.9, 25]


def mad(values):
    return 1.4826 * np.median(np.abs(values - np.median(values)))


def aperture(hdu, x, y, fwhm):
    sigma = fwhm / 2.355
    radius = max(8, int(4 * sigma))
    ix, iy = int(round(x)), int(round(y))
    if not 0 <= x < hdu.shape[1] or not 0 <= y < hdu.shape[0]:
        return
    left, right = max(0, ix-radius), min(hdu.shape[1], ix+radius+1)
    bottom, top = max(0, iy-radius), min(hdu.shape[0], iy+radius+1)
    obs = hdu.section[bottom:top, left:right].astype(float)
    j, i = np.mgrid[bottom:top, left:right]
    psf = np.exp(-.5 * ((i-x)**2 + (j-y)**2) / sigma**2) / (2 * np.pi * sigma**2)
    valid = np.isfinite(obs) & (obs != 0)
    if psf[valid].sum() < .75:
        return
    psf = psf[valid]
    obs = obs[valid]
    matched = psf - psf.mean()
    weight = matched / np.sum(psf * matched)
    return float(np.sum(obs * weight)), psf, weight, obs
