"""Search all raw ground-based ITF measurements around the five January nights."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from datetime import date
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from dynamics import ARCSEC,geometry,sites
from dynamics import approximate,fit_tracks,points,predict,rms
from dynamics import SYSTEM_EPOCH,read_row

ID = "H443133"
WINDOW = 45
GUARD_DEG = .90
FAMILY_RMS = .35
OPTICAL = frozenset("CBcAPMT")


def unpack():
    fixed=json.loads((HERE.parent/"joined.json").read_text())[ID]
    family=json.loads((HERE.parent/"five/families.json").read_text())[ID]
    checks=json.loads((HERE.parent/"five/checks.json").read_text())
    nominal=fixed["fit"]
    endpoints=checks["endpoints_only"]
    selected=np.asarray(family["astrometric_grid"])[:,0]<=FAMILY_RMS
    keys=[dict(label="five nights",training_rms_arcsec=nominal["rms_arcsec"],**nominal),
          dict(label="two endpoints",training_rms_arcsec=None,**endpoints)]
    for row,state in zip(np.asarray(family["astrometric_grid"])[selected],np.asarray(family["states"])[selected]):
        keys.append(dict(label="family",training_rms_arcsec=float(row[0]),radius_au=float(row[1]),
                         radial_parameter=float(row[2]),state=state.tolist(),reference_tdb_mjd=family["epoch"]))
    return fixed, keys


def radec(vectors):
    return np.rad2deg(np.column_stack([np.arctan2(vectors[:,1],vectors[:,0])%(2*np.pi),
                                      np.arcsin(vectors[:,2])]))


def guard_table(days, states):
    sample_day=np.asarray([v+h for v in days for h in (0,.5,1.)])
    times=Time(sample_day,format="mjd",scale="utc")
    earth=(get_body_barycentric("earth",times)-get_body_barycentric("sun",times)).xyz.to_value(u.au).T
    all_vectors=np.array([approximate(np.asarray(s["state"]),times.tdb.mjd-s["reference_tdb_mjd"],earth)
                          for s in states])
    sky=np.array([radec(v) for v in all_vectors]).reshape(len(states),len(days),3,2)
    centers=sky[0,:,1]
    scale=np.column_stack([np.cos(np.deg2rad(centers[:,1])),np.ones(len(days))])
    extent=np.max(np.linalg.norm((sky-centers[None,:,None,:])*scale[None,:,None,:],axis=-1),axis=(0,2))
    keys={}
    daily=[]
    for day,center,r, samples in zip(days,centers,extent,sky[:,:,1,:].transpose(1,0,2)):
        d=date.fromordinal(int(day)+SYSTEM_EPOCH)
        keys[d.strftime("%Y %m %d")]=(center,r+GUARD_DEG)
        for index,(ra,dec) in enumerate(samples):
            daily.append(dict(state_index=index,utc=d.isoformat()+"T12:00:00",ra_deg=float(ra),dec_deg=float(dec)))
    return keys,daily


def raw(path,lookup,locations):
    counts=Counter()
    sites_seen=Counter()
    types_seen=Counter()
    nearby=[]
    dates={}
    with gzip.open(path,"rt",encoding="ascii",errors="replace") as stream:
        for line in stream:
            counts["snapshot_rows"]+=1
            day=line[15:25]
            if day not in lookup:
                continue
            counts["rows_within_date_range"]+=1
            kind=line[14:15]
            types_seen[kind]+=1
            if kind not in OPTICAL:
                continue
            station=line[77:80]
            if station not in locations:
                counts["unknown_station"]+=1
                continue
            counts["eligible_optical_rows"]+=1
            sites_seen[station]+=1
            try:
                time,ra,dec=read_row(line,dates)
            except ValueError:
                counts["malformed_optical_rows"]+=1
                continue
            (ref_ra,ref_dec),radius=lookup[day]
            dx=((ra-ref_ra+180)%360-180)*np.cos(np.deg2rad(ref_dec))
            if np.hypot(dx,dec-ref_dec)<=radius:
                nearby.append(dict(station=station,t=time,radec=[ra,dec],id=line[:12].strip(),
                                   obs80=line.rstrip("\r\n"),
                                   site_night=int(time+locations[station].lon.deg/360-.5)))
    return nearby,counts,sites_seen,types_seen


def controls_for(rows,vectors,obs_sky, basis, is_extra):
    if not np.any(is_extra):
        return {}
    out_rows=[r for r,keep in zip(rows,is_extra) if keep]
    vectors,obs_sky,basis=vectors[:,is_extra],obs_sky[is_extra],basis[is_extra]
    groups=list(dict.fromkeys((r["station"],r["site_night"]) for r in out_rows))
    group_id={g:i for i,g in enumerate(groups)}
    codes=np.array([group_id[r["station"],r["site_night"]] for r in out_rows])
    rng=np.random.default_rng(443133)
    # Shift positions coherently per observing night, preserving the original
    # times, population, brightness, and clustering of isolated measurements.
    result={}
    for lo,hi in ((12,120),(600,1800)):
        trials=[]
        for _ in range(128):
            angles=rng.uniform(0,2*np.pi,len(groups))
            radii=rng.uniform(lo**2,hi**2,len(groups))**.5
            offset=np.column_stack([np.cos(angles),np.sin(angles)])*radii[:,None]
            shifted=obs_sky+np.einsum("ni,nij->nj",offset[codes]/ARCSEC,basis)
            shifted/=np.linalg.norm(shifted,axis=-1,keepdims=True)
            errors=np.min(np.linalg.norm(vectors-shifted,axis=-1),axis=0)*ARCSEC
            sample=errors
            trials.append(dict(minimum_arcsec=float(sample.min()),within_1_arcsec=int(np.sum(sample<=1)),
                               within_3_arcsec=int(np.sum(sample<=3))))
        result[f"{lo}-{hi}"]=trials
    return result


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("snapshot",type=Path)
    parser.add_argument("observatories",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    iers.conf.auto_download=False
    with args.snapshot.open("rb") as stream:
        sha=hashlib.file_digest(stream,"sha256").hexdigest()
    locations=sites(args.observatories)
    fixed,states=unpack()
    tracks=fixed["tracks"]
    days=np.arange(int(tracks[0]["t"])-WINDOW,int(tracks[-1]["t"])+WINDOW+1)
    lookup,geocentric=guard_table(days,states)
    rows,counts,station_count,types=raw(args.snapshot,lookup,locations)
    training={line for track in tracks for line in track["obs80"]}
    anchor_nights={r["night"] for r in tracks}
    anchor_times=np.asarray([r["t"] for r in tracks])
    if not training.issubset({r["obs80"] for r in rows}):
        raise ValueError("Reproduction failed to recover all 80-column observations")
    time,obs,_,sky,basis=geometry(rows,locations)
    vectors=np.array([approximate(np.asarray(v["state"]),time-v["reference_tdb_mjd"],obs) for v in states])
    errors=np.linalg.norm(vectors-sky,axis=-1)*ARCSEC
    exact=np.array([predict(s,rows,locations) for s in states[:2]])
    best=np.argmin(errors,axis=0)
    is_extra=np.asarray([r["site_night"] not in anchor_nights if r["station"]=="T09" else
                         np.min(np.abs(r["t"]-anchor_times))>.5 for r in rows])
    for i,row in enumerate(rows):
        row.update(used=row["obs80"] in training,outside_original_nights=bool(is_extra[i]),
                   nearest_state_index=int(best[i]),nearest_state_error_arcsec=float(errors[best[i],i]),
                   nominal_error_arcsec=float(exact[0,i]),endpoints_error_arcsec=float(exact[1,i]),
                   nearest_state_sky_deg=radec(vectors[best[i],i:i+1])[0].tolist(),
                   utc=Time(row["t"],format="mjd",scale="utc").isot)
    groups=defaultdict(list)
    for row in rows:
        if row["outside_original_nights"]:
            groups[(row["station"],row["site_night"],row["id"])].append(row)
    finalists=[]
    for (site,day,label), group in sorted(groups.items(),key=lambda v:min(o["nearest_state_error_arcsec"] for o in v[1]))[:16]:
        nearby=min(o["nearest_state_error_arcsec"] for o in group)
        item=dict(station=site,night=day,id=label,count=len(group),min_grid_arcsec=nearby,points=group)
        if nearby<=120:
            unique=sorted({(r["t"],*r["radec"]) for r in group})
            candidate=dict(station=site,observations=[list(r) for r in unique])
            fit=fit_tracks(tracks+[candidate],locations,(28,35,42,55,75,120,195))
            item["refitted"]={"state":fit["state"],"epoch_tdb_mjd":fit["reference_tdb_mjd"],
                              "historical_rms_arcsec":rms(predict(fit,points(tracks),locations)),
                              "added_night_rms_arcsec":rms(predict(fit,points([candidate]),locations))}
        finalists.append(item)
    known=[r for r in rows if r["used"] and not r["id"]==ID]
    held={k:rms([r["endpoints_error_arcsec"] for r in known if r["id"]==k]) for k in sorted({r["id"] for r in known})}
    empirical=controls_for(rows,vectors,sky,basis,is_extra)
    all_extra=sum(is_extra)
    result=dict(sha256=sha,dates=[min(lookup),max(lookup)],counts=counts,sites=station_count,note2=types,
                states=states,selected_rows=len(rows),out_of_sample_rows=int(all_extra),guard_deg=GUARD_DEG,
                same_night_unlisted=[r for r in rows if not r["used"] and not r["outside_original_nights"]
                                      and r["nearest_state_error_arcsec"]<=3],
                out_of_sample_within_3=[r for r in rows if r["outside_original_nights"] and r["nearest_state_error_arcsec"]<=3],
                nearest_unseen_nights=finalists,endpoint_control_rms_arcsec=held,offset_trials=empirical,
                max_approximation_delta_arcsec=float(np.max(np.abs(exact-errors[:2]))))
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    with (args.output.parent/"paths.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=geocentric[0])
        writer.writeheader()
        writer.writerows(geocentric)
    with (args.output.parent/"nearby-observations.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(counts,len(rows),int(all_extra),len(states),held,flush=True)
    print([(r["id"],r["station"],r["min_grid_arcsec"],r.get("refitted",{}).get("added_night_rms_arcsec"))
           for r in finalists[:5]],flush=True)


if __name__=="__main__":
    main()
