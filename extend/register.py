"""Measure a robust local Gaia correction to each Blanco image's native WCS."""
import csv
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter


class Registered:
    def __init__(self, wcs, coefficients):
        self.wcs, self.coefficients = wcs, coefficients

    def all_world2pix(self, coords, origin, quiet=False):
        native = self.wcs.all_world2pix(coords, origin, quiet=quiet)
        return native + design(native) @ self.coefficients


def design(xy):
    return np.column_stack((np.ones(len(xy)), (xy[:, 0]-1024)/1024, (xy[:, 1]-2048)/2048))


def references(csvfile, epoch):
    with Path(csvfile).open() as f:
        rows = list(csv.DictReader(f))
    positions = []
    for row in rows:
        ra, dec = (float(row[k]) for k in ('ra','dec'))
        east, north = (float(row[k] or 0) for k in ('pmra','pmdec'))
        positions.append([ra + (epoch-2016)*east/3.6e6/np.cos(np.deg2rad(dec)),
                          dec + (epoch-2016)*north/3.6e6])
    return np.array(positions)


def solution(im, wcs, coords):
    positions = wcs.all_world2pix(coords,0,quiet=True)
    picks = []
    deltas = []
    for n, (x,y) in enumerate(positions):
        if not (26<x<im.shape[1]-26 and 26<y<im.shape[0]-26):
            continue
        ix,iy = round(x),round(y)
        patch = im[iy-23:iy+24,ix-23:ix+24].astype(float)
        if not np.isfinite(patch).all():
            continue
        back=np.median(patch)
        blur=gaussian_filter(patch-back,1.4)
        noise = 1.4826*np.median(abs(blur-np.median(blur)))
        cy,cx=np.unravel_index(np.argmax(blur[5:-5,5:-5]),(37,37))
        cx+=5
        cy+=5
        if noise<=0 or blur[cy,cx]<12*noise:
            continue
        core=patch[cy-3:cy+4,cx-3:cx+4]
        flux=np.maximum(core-back,0)
        gy,gx=np.mgrid[-3:4,-3:4]
        centroid = np.array([ix+cx-23+np.sum(gx*flux)/np.sum(flux),
                             iy+cy-23+np.sum(gy*flux)/np.sum(flux)])
        picks.append(n)
        deltas.append(centroid-[x,y])
    if len(picks)<12:
        return None
    raw=np.asarray(deltas)
    xy=positions[picks]
    design_matrix=design(xy)
    norm=lambda x:np.linalg.norm(x,axis=1)
    valid=norm(raw-np.median(raw,axis=0))<5
    withheld=np.arange(len(picks))%4==0
    train=valid & ~withheld
    if train.sum()<8:
        return None
    for i in range(3):
        coef=np.linalg.lstsq(design_matrix[train],raw[train],rcond=None)[0]
        diff=raw-design_matrix@coef
        radius=max(.8,3*np.median(norm(diff[train])))
        update=norm(diff)<radius
        if (train & update).sum()<8:
            break
        train &= update
    coef=np.linalg.lstsq(design_matrix[train],raw[train],rcond=None)[0]
    diff=raw-design_matrix@coef
    test=valid & withheld
    details=dict(stars=len(picks),train=int(train.sum()),test=int(test.sum()),coef=coef.tolist(),
                 median_test_before_px=float(np.median(norm(raw[test]))) if test.any() else None,
                 median_test_after_px=float(np.median(norm(diff[test]))) if test.any() else None)
    return Registered(wcs,coef),details
