"""Verify the January VISTA and Pan-STARRS native footprints and masks."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import warnings

from astropy.coordinates import EarthLocation
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
import astropy.units as u
import numpy as np

from pixels import HERE, CTIO, approximate, station_vectors

PARANAL=EarthLocation.from_geodetic(-70.404,-24.627,2635)
HALEAKALA=EarthLocation.from_geodetic(-156.258,20.707,3055)

FILES={
 "vista-one.fits.fz":"VCAM.2015-01-16T08:20:56.127",
 "vista-two.fits.fz":"VCAM.2015-01-16T07:44:24.734",
 "vista-three.fits.fz":"VCAM.2015-01-16T08:51:51.196",
}


def measure(path,family):
    vista=path.name in FILES
    site=PARANAL if vista else HALEAKALA
    with fits.open(path) as h:
        header=h[0].header
        time=Time([header["MJD-OBS"]],format="mjd",scale="utc" if vista else "tai")
        time+=float(header["EXPTIME"])/2*u.s
        observer=station_vectors(time)+(site.get_gcrs_posvel(time)[0]-CTIO.get_gcrs_posvel(time)[0]).xyz.to_value(u.au).T
        look=np.array([approximate(np.array(s),time.tdb.mjd-family["epoch"],observer)[0] for s in family["states"]])
        ra=np.rad2deg(np.arctan2(look[:,1],look[:,0]))%360
        dec=np.rad2deg(np.arcsin(np.clip(look[:,2],-1.,1.)))
        chips=[]
        for unit in h[1:] if vista else h:
            wcs=WCS(unit.header,naxis=2)
            x,y=wcs.all_world2pix(ra,dec,0,quiet=True)
            edge=np.minimum.reduce([x,y,unit.shape[1]-1-x,unit.shape[0]-1-y])
            within=edge>=0
            if vista:
                valid=0
            else:
                valid=int(np.isfinite(unit.data[np.round(y[within]).astype(int),np.round(x[within]).astype(int)]).sum())
            chips.append(dict(name=unit.name,shape=unit.shape,family_best_edge=float(np.nanmax(edge)),
                              family_on_detector=int(within.sum()),family_active=valid))
        raw=not vista and int(np.isfinite(h[0].data).sum())
    return dict(file=path.name,archive_id=FILES.get(path.name,path.stem),utc_mid=str(time.utc.isot[0]),
                sha256=sha256(path.read_bytes()).hexdigest(),band="Y" if vista else "i",exptime=header["EXPTIME"],
                family_ra=[float(ra.min()),float(ra.max())],family_dec=[float(dec.min()),float(dec.max())],
                finite_pixels=raw if not vista else None,
                nearest=sorted(chips,key=lambda c:c["family_best_edge"],reverse=True)[:2])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    options=parser.parse_args()
    iers.conf.auto_download=False
    warnings.filterwarnings("ignore",category=Warning,module="astropy")
    family=json.loads((HERE.parent/"five/families.json").read_text())["H443133"]
    files=[options.cache/n for n in FILES]+list(sorted(options.cache.glob("ps1-57024-*.fits")))
    result=[measure(p,family) for p in files]
    (HERE/"other-footprints.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
