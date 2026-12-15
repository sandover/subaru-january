"""Check each relevant DECam chip and retrieve the public native pixels."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import sys
import warnings

from astropy.coordinates import EarthLocation, get_body_barycentric, SkyCoord
from astropy.time import Time
import astropy.units as u
from astropy.utils import iers
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np
import requests

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]),str(HERE)]
from chips import fetch
from cutouts import detector_header
from dynamics import model, approximate

CTIO=EarthLocation.from_geodetic(-70.8065,-30.169,2200)
ARCHIVE="https://astroarchive.noirlab.edu/api"
TARGET_DAYS={"2015-01-07","2015-01-13","2015-02-01"}


def station_vectors(time):
    observer=(get_body_barycentric("earth",time)-get_body_barycentric("sun",time)).xyz.to_value(u.au).T
    observer+=CTIO.get_gcrs_posvel(time)[0].xyz.to_value(u.au).T
    return observer


def project(fit,time):
    observer=station_vectors(time)
    vec=model(np.array(fit["state"]),time.tdb.mjd-fit["reference_tdb_mjd"],observer)
    return SkyCoord(*vec.T,representation_type="cartesian").spherical


def pointings(cache):
    rows=json.loads((cache/"noirlab.json").read_text())[1:]
    content=(cache/"ssois-all.html").read_text()
    by_exp={}
    for row in rows:
        if not row["DATE-OBS"] or row["DATE-OBS"][:10] not in TARGET_DAYS or not row["EXPNUM"] or row["exposure"]<80:
            continue
        filename=Path(row["archive_filename"]).name
        prefix=filename.split("_ooi_")[0]
        if not re.search(re.escape(prefix)+r"_(?:ooi|opi|ori)",content):
            continue
        current=by_exp.get(row["EXPNUM"])
        if current is None or ("_v1." in filename and "_v1." not in current["archive_filename"]):
            by_exp[row["EXPNUM"]]={k:v for k,v in row.items() if not k.startswith("file:")}
    return sorted(by_exp.values(),key=lambda row:row["DATE-OBS"])


def inspect(row,target,family,cache,do_download):
    ident=row["EXPNUM"]
    file=cache/"headers"/f"{ident}.json"
    if not file.exists():
        try:
            response=requests.get(f"{ARCHIVE}/header/{row['md5sum']}/",params={"format":"json"},timeout=40)
            response.raise_for_status()
            data=response.json()
            if not isinstance(data,list) or len(data)<2 or data[0].get("EXPNUM")!=ident:
                raise ValueError("unexpected detector header output")
            file.write_bytes(response.content)
        except (requests.RequestException,ValueError) as error:
            return dict(**row,target=target,coverage=[],error=str(error))
    else:
        data=json.loads(file.read_text())
    coverage=[]
    nearest=[]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",FITSFixedWarning)
        for hdu,h in enumerate(data[1:],1):
            if "CTYPE1" not in h: continue
            wcs=WCS(detector_header(h),naxis=2)
            x,y=wcs.all_world2pix(np.vstack([target,family]),0,quiet=True).T
            edges=np.minimum.reduce([x,y,h["NAXIS1"]-1-x,h["NAXIS2"]-1-y])
            if not np.isfinite(edges).any(): continue
            item=dict(index=hdu,ccd=h["EXTNAME"],x=float(x[0]),y=float(y[0]),edge=float(edges[0]),
                      best_family_edge=float(np.nanmax(edges[1:])),family_states_on_chip=int(np.count_nonzero(edges[1:]>=0)),
                      zp=h.get("MAGZERO",data[0].get("MAGZERO")),
                      seeing=h.get("FWHM",data[0].get("SEEING")),photdepth=data[0].get("PHOTDPTH"))
            nearest.append(item)
            if item["family_states_on_chip"]:
                coverage.append(item)
    print(ident,row["DATE-OBS"],row["ifilter"].split()[0],[(d["ccd"],round(d["edge"])) for d in coverage],flush=True)
    if do_download:
        for detector in coverage:
            name,status=fetch(cache/"chips",row,detector["index"],detector["ccd"])
            detector.update(file=name,status=status)
    nearest.sort(key=lambda d:d["best_family_edge"],reverse=True)
    return dict(**row,target=target,coverage=coverage,nearest=nearest[:2])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--headers-only",action="store_true")
    parser.add_argument("--dates",nargs="+",default=["2015-01-13"])
    parser.add_argument("--bands",nargs="+",default=["r","i","z"])
    args=parser.parse_args()
    iers.conf.auto_download=False
    cache=args.cache
    for folder in ("headers","chips"):
        (cache/folder).mkdir(exist_ok=True)
    fit=json.loads((HERE.parent/"joined.json").read_text())["H443133"]["fit"]
    rows=pointings(cache)
    choices=[a for a in rows if a["DATE-OBS"][:10] in args.dates and a["ifilter"].split()[0] in args.bands]
    mid=Time([r["DATE-OBS"] for r in choices])+np.array([r["exposure"] for r in choices])/2*u.s
    sky=project(fit,mid)
    family=json.loads((HERE.parent/"five/families.json").read_text())["H443133"]
    observer=station_vectors(mid)
    trajectories=np.array([approximate(np.array(state),mid.tdb.mjd-family["epoch"],observer) for state in family["states"]])
    ra=np.rad2deg(np.arctan2(trajectories[:,:,1],trajectories[:,:,0]))%360
    dec=np.rad2deg(np.arcsin(np.clip(trajectories[:,:,2],-1.,1.)))
    tasks=[(dict(**row,utc_mid=str(utc)),[float(lon),float(lat)],np.column_stack([ra[:,k],dec[:,k]]))
           for k,(row,utc,lon,lat) in enumerate(zip(choices,mid.isot,sky.lon.deg,sky.lat.deg,strict=True))]
    with ThreadPoolExecutor(max_workers=7) as pool:
        output=list(pool.map(lambda pair:inspect(*pair,cache,not args.headers_only),tasks))
    name="coverage-"+"_".join(args.dates)+".json"
    (HERE/name).write_text(json.dumps(dict(available_candidates=len(rows),selected=output),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
