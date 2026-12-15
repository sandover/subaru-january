"""Force the compatible January orbit family on exposed DECam detector edges."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import warnings

from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
import numpy as np

from pixels import HERE, approximate, station_vectors


from measure import aperture, mad

TRIALS=np.array([0,*range(-80,0,8),*range(8,81,8)])
MAGS=(23.5,24.2,24.5,24.9,25.2)


class Crop:
    def __init__(self, section):
        self.section=section
        self.shape=section.shape


def image_record(path, row, wcs_points):
    with fits.open(path,memmap=True) as f:
        primary,hdu=f[0].header,f[1]
        wcs=WCS(hdu.header,naxis=2)
        coords=wcs.all_world2pix(wcs_points,0,quiet=True)
        exposed=(coords[:,0]>=7)&(coords[:,0]<hdu.shape[1]-7)&(coords[:,1]>=7)&(coords[:,1]<hdu.shape[0]-7)
        if not exposed.any(): return None
        interval=coords[exposed]
        left=max(0,int(np.floor(interval[:,0].min()-100)))
        right=min(hdu.shape[1],int(np.ceil(interval[:,0].max()+100)))
        bottom=max(0,int(np.floor(interval[:,1].min()-10)))
        top=min(hdu.shape[0],int(np.ceil(interval[:,1].max()+12)))
        crop=Crop(hdu.section[bottom:top,left:right].astype(float))
        zp=float(hdu.header.get("MAGZERO",primary.get("MAGZERO",np.nan)))
        sigma=float(hdu.header.get("FWHM",4.5))
    good=set()
    results=np.full((len(coords),len(TRIALS)),np.nan)
    for i,(x,y) in enumerate(coords-[left,bottom]):
        if not exposed[i]: continue
        for j,dx in enumerate(TRIALS):
            result=aperture(crop,x+dx,y,sigma)
            if result is not None:
                results[i,j]=result[0]
        if np.isfinite(results[i,0]) and np.isfinite(results[i,1:]).sum()>=8:
            good.add(i)
    return dict(expnum=row["EXPNUM"],file=path.name,sha256=sha256(path.read_bytes()).hexdigest(),
                band=row["ifilter"].split()[0],mjd=Time(row["utc_mid"]).mjd,zp=zp,fwhm=sigma,
                eligible=sorted(good),raw=results)


def combinations(frames,nstates):
    grouped={}
    for band in "riz":
        exposures=[f for f in frames if f["band"]==band]
        report=[]
        for i in range(nstates):
            rows=[f for f in exposures if i in f["eligible"]]
            if len(rows)<2: continue
            flux=np.array([r["raw"][i] for r in rows])
            valid=np.isfinite(flux).all(axis=0)
            if valid[1:].sum()<8: continue
            values=flux[:,valid]
            zero=np.median(values[:,1:],axis=1)
            spread=np.array([mad(a) for a in values[:,1:]])
            if not np.all(spread>0): continue
            ref=10**(.4*(np.array([r["zp"] for r in rows])-24.))
            weights=(ref/spread)**2
            stack=np.sum(weights[:,None]*(values-zero[:,None])/ref[:,None],axis=0)/sum(weights)
            baseline=np.median(stack[1:])
            noise=mad(stack[1:])
            if noise<=0:continue
            flux0=stack[0]-baseline
            injected={str(m):np.mean((stack[1:]-baseline+10**(.4*(24.-m)))>=5*noise) for m in MAGS}
            report.append(dict(state=i,frames=[r["expnum"] for r in rows],controls=int(valid[1:].sum()),
                               score=float(flux0/noise),local_5sigma_mag=float(24-2.5*np.log10(5*noise)),
                               relative_fluxes=((values[:,0]-zero)/ref).tolist(),injected_fraction=injected))
        grouped[band]=dict(rows=report,states=len(report),peak=max(report,key=lambda x:x["score"],default=None))
    return grouped


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    args=parser.parse_args()
    iers.conf.auto_download=False
    warnings.filterwarnings("ignore",category=Warning,module="astropy.wcs")
    report=json.loads((HERE/"coverage-2015-01-07.json").read_text())["selected"]
    rows=[r for r in report if r["coverage"]]
    epochs=Time([r["utc_mid"] for r in rows])
    family=json.loads((HERE.parent/"five/families.json").read_text())["H443133"]
    observer=station_vectors(epochs)
    trajectories=np.array([approximate(np.array(state),epochs.tdb.mjd-family["epoch"],observer)
                           for state in family["states"]])
    ra=np.rad2deg(np.arctan2(trajectories[:,:,1],trajectories[:,:,0]))%360
    dec=np.rad2deg(np.arcsin(np.clip(trajectories[:,:,2],-1.,1.)))
    matched=[]
    for k,row in enumerate(rows):
        detector=row["coverage"][0]
        file=args.cache/"chips"/detector["file"]
        if file.exists():
            frame=image_record(file,row,np.column_stack([ra[:,k],dec[:,k]]))
            if frame is not None:
                matched.append(frame)
    report=combinations(matched,len(trajectories))
    out=dict(states_total=len(trajectories),measurements=report,
             native_frames=[{k:v for k,v in f.items() if k!="raw"} for f in matched])
    (HERE/"edge-results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
