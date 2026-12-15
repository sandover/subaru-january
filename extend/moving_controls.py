"""Compare actual motion of two known asteroids across the March i frames."""
import argparse
import json
from pathlib import Path
import sys

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from astropy.wcs import WCS
import numpy as np

HERE = Path(__file__).resolve().parent
from measure import cut, matched, clipped_noise, DISTANCE, SCALE
from register import references, solution

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('cache',type=Path)
a=p.parse_args()
known=('2001 UC212','2001 XJ8')
tracks={}
for exposure,slug in [(524695,'4b0e36a0'),(524698,'de78344c')]:
    raw=json.loads((HERE/f'march-skybot-{exposure}.json').read_text())['rows']
    path=next(a.cache.glob(f'{slug}*.fits.fz'))
    with fits.open(path) as f:
        h, chip = f[0].header, f[1].header
        im = f[1].data
        wcs,_=solution(im,WCS(chip,naxis=2),references(HERE/'march-gaia.csv',Time(h['DATE-OBS']).jyear))
        width = float(chip.get('FWHM',4.5))/2.355
        for line in raw.splitlines():
            if not any(f'| {s} |' in line for s in known):
                continue
            _,name,ra,dec,_,v,*_=[x.strip() for x in line.split('|')]
            sky = SkyCoord(ra,dec,unit=(u.hourangle,u.deg))
            pred=np.array([sky.ra.deg,sky.dec.deg])
            stamp=cut(im,wcs,pred)
            if stamp is None:
                continue
            image=matched(stamp,width)
            back,noise=clipped_noise(image)
            iy,ix=np.unravel_index(np.argmax(np.where(DISTANCE<20,image,-np.inf)),image.shape)
            delta = (np.array([ix,iy])-60)*SCALE
            measured=pred+delta/(3600*np.array([np.cos(sky.dec.rad),1]))
            tracks.setdefault(name,[]).append(dict(expnum=exposure, predicted=pred.tolist(), measured=measured.tolist(),
                              offset_arcsec=delta.tolist(), peak_score=float((image[iy,ix]-back)/noise), v=float(v)))
result={}
for name, seq in tracks.items():
    one,two=seq
    ds=np.array([np.cos(np.deg2rad(one['predicted'][1])),1])*3600
    pred=(np.array(two['predicted'])-one['predicted'])*ds
    measured=(np.array(two['measured'])-one['measured'])*ds
    result[name]=dict(images=seq, predicted_change_arcsec=pred.tolist(), measured_change_arcsec=measured.tolist(),
                      motion_error_arcsec=float(np.linalg.norm(measured-pred)))
(HERE/'march-controls.json').write_text(json.dumps(result,indent=2)+'\n')
for key,r in result.items():print(key,r['predicted_change_arcsec'],r['measured_change_arcsec'],r['motion_error_arcsec'])
