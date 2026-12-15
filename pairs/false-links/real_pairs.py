"""Compare the five-night link with unshifted, speed-matched Subaru endpoint pairs."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import gzip
import hashlib
from itertools import permutations
import json
from pathlib import Path
import sys

from astropy.utils import iers
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from dynamics import ARCSEC,MU,geometry,sites
from dynamics import approximate,points,rms
from dynamics import fit,read_row

CENTER=np.array([149.45,1.40])
SCALE=np.array([np.cos(np.deg2rad(CENTER[1])),1.])
LOCAL=2.2
REGION=12.
PAIR_LIMIT=1.3
TRAINING_RMS=.50
HELD_RMS=.35
MASK={"H443133","H474186","H474185","H474183"}


def read_pool(path):
    counts=Counter()
    groups=defaultdict(list)
    raw=defaultdict(list)
    dates={}
    with gzip.open(path,"rt",encoding="ascii",errors="replace") as stream:
        for line in stream:
            counts["snapshot_rows"]+=1
            line=line.rstrip("\r\n")
            if len(line)!=80 or line[77:]!="T09" or line[14] not in "CB":
                continue
            year,month,day=map(int,line[15:25].split())
            if month not in (12,1,2,3) or month==12 and day<2 or month==3 and day>7:
                continue
            counts["season_subaru_rows"]+=1
            try:
                time,ra,dec=read_row(line,dates)
            except ValueError:
                continue
            if np.linalg.norm((np.array([ra,dec])-CENTER)*SCALE)>REGION:
                continue
            counts["region_subaru_rows"]+=1
            label=line[:12].strip()
            if label in MASK:
                counts["masked_target_rows"]+=1
                continue
            night=int(time-22/24)
            groups[night,label].append((time,ra,dec,line))
            raw[night].append([ra,dec])
    tracks=[]
    for (day,label), rows in groups.items():
        known=fit(rows,minimum=2) if len(rows)>=2 else None
        if known:
            tracks.append(dict(known,id=label,night=day,station="T09"))
        elif len(rows)>=2 and np.ptp([r[0] for r in rows])>=8/1440:
            # Preserve genuine short pairs for the withheld-date check.
            xy=np.array(sorted(set(r[:3] for r in rows)))
            if len(np.unique(xy[:,0]))<2:
                continue
            t=xy[:,0].mean()
            sky=(xy[:,1:]-xy[:,1:].mean(axis=0))*SCALE*3600
            slope=np.linalg.lstsq(((xy[:,0]-t)*24)[:,None],sky,rcond=None)[0][0]
            if np.linalg.norm(slope)<=12 and np.ptp(xy[:,0])<15/1440:
                tracks.append(dict(t=float(t),id=label,night=day,station="T09",rate=slope.tolist(),
                                   radec=xy[:,1:].mean(axis=0).tolist(),observations=xy.tolist(),
                                   obs80=[r[3] for r in rows],short_pair=True))
    return sorted(tracks,key=lambda r:r["t"]),raw,counts


def within_dates(start,end):
    return 3.5<=end["t"]-start["t"]<=6.5


def speed_selected(track):
    return (-5.25<=track["rate"][0]<=-1.4 and abs(track["rate"][1])<=2.
            and np.ptp(np.asarray(track["observations"])[:,0])>=15/1440)


def matched_pairs(tracks):
    endpoints=[r for r in tracks if speed_selected(r)]
    for start in endpoints:
        for finish in endpoints:
            if not within_dates(start,finish):
                continue
            dt=(finish["t"]-start["t"])*24
            jump=(np.array(finish["radec"])-start["radec"])*SCALE*3600/dt
            mean=.5*(np.array(start["rate"])+finish["rate"])
            if np.linalg.norm(jump-mean)<=PAIR_LIMIT:
                yield start,finish


def endpoint_family(pair, locations):
    time,observer,_,sky,basis=geometry(points(pair),locations)
    dt=time-time[0]
    ray=sky[0]
    site=observer[0]
    axis=basis[0]
    states=[]
    best=None
    for radius in np.arange(24.,80.1,1.):
        projection = site@ray
        distance=np.sqrt(radius**2 - site@site + projection**2)-projection
        origin=site+distance*ray
        tangential=((observer[-1]+distance*sky[-1]-origin)/dt[-1])@axis.T
        escape=np.sqrt(2*MU/radius)
        for fraction in (-.85,-.425,0.,.425,.85):
            limit=np.sqrt(1-fraction**2)*escape
            guess=tangential/limit
            mag=np.linalg.norm(guess)
            if mag>.95:
                guess*=.95/mag
            params=np.r_[0.,0.,guess/np.sqrt(1-guess@guess)]

            def state(x):
                dr=ray+x[:2]@axis/ARCSEC
                p=site+distance*dr/np.linalg.norm(dr)
                v=fraction*escape*ray+limit*(x[2:]@axis)/np.sqrt(1+x[2:]@x[2:])
                return np.r_[p,v]

            def objective(x):
                return ((approximate(state(x),dt,observer)-sky)*ARCSEC).ravel()

            result=least_squares(objective,params,x_scale=[2.,2.,1.,1.],max_nfev=24)
            score=float(np.linalg.norm(result.fun)/np.sqrt(len(dt)))
            values=dict(state=state(result.x).tolist(),reference_tdb_mjd=float(time[0]),training_rms_arcsec=score,
                        radius_au=float(radius),radial_fraction=fraction)
            if best is None or score<best["training_rms_arcsec"]:
                best=values
            if score<=TRAINING_RMS:
                states.append(values)
    return best,states


def held_candidates(start,finish,tracks):
    left=np.asarray(start["radec"])
    right=np.asarray(finish["radec"])
    possible=[]
    for track in tracks:
        if not start["night"]<track["night"]<finish["night"]:
            continue
        use=(track["t"]-start["t"])/(finish["t"]-start["t"])
        guide=left+use*(right-left)
        if np.linalg.norm((np.asarray(track["radec"])-guide)*SCALE)<=.25:
            possible.append(track)
    return possible


def coverage_nights(start,finish,raw):
    left=np.asarray(start["radec"])
    right=np.asarray(finish["radec"])
    nights=[]
    for night in sorted(raw):
        if start["night"]<night<finish["night"]:
            fraction=(night-start["night"])/(finish["night"]-start["night"])
            guide=left+fraction*(right-left)
            if np.min(np.linalg.norm((np.asarray(raw[night])-guide)*SCALE,axis=1))<=.23:
                nights.append(night)
    return nights


def held_counts(samples, family, locations):
    if not samples or not family:
        return dict(max_035=0,max_075=0,nearest_interiors=[],one_state_held=[])
    points_flat=[point for t in samples for point in points([t])]
    time,observer,_,direction,_=geometry(points_flat,locations)
    n=np.cumsum([0]+[len(t["observations"]) for t in samples])
    errors=[]
    for item in family:
        calculated=approximate(np.asarray(item["state"]),time-item["reference_tdb_mjd"],observer)
        point_error=np.linalg.norm(calculated-direction,axis=-1)*ARCSEC
        errors.append([rms(point_error[a:b]) for a,b in zip(n[:-1],n[1:])])
    errors=np.asarray(errors)
    distinct=np.array([t["night"] for t in samples])
    ids=[t["id"] for t in samples]
    order=sorted(range(len(samples)),key=lambda i:float(np.min(errors[:,i])))
    nightly_rms=np.stack([np.min(errors[:,distinct==d],axis=1) for d in np.unique(distinct)],axis=1)
    hits=np.sum(nightly_rms<=HELD_RMS,axis=1)
    best=int(np.lexsort((np.sum(np.minimum(nightly_rms,10.),axis=1),-hits))[0])
    same_path=[]
    for day in np.unique(distinct):
        group=np.flatnonzero(distinct==day)
        i=int(group[np.argmin(errors[best,group])])
        error=float(errors[best,i])
        same_path.append(dict(id=ids[i],night=int(day),rms_arcsec=error))
    return dict(max_035=int(max(hits)), max_075=int(np.max(np.sum(nightly_rms<=.75,axis=1))),
                nearest_interiors=[dict(id=ids[i],night=int(distinct[i]),rms_arcsec=float(np.min(errors[:,i])))
                                   for i in order[:12]],
                one_state_held=same_path, best_state=family[best])


def run_pair(pair,pool,raw,locations):
    start,finish=pair
    features=dict(labels=[start["id"],finish["id"]],mjd=[start["t"],finish["t"]],
                  same_original_label=start["id"]==finish["id"],
                  near_target_sky=bool(all(np.linalg.norm((np.asarray(t["radec"])-CENTER)*SCALE)<=LOCAL for t in pair)),
                  same_run=start["night"]==57037 and finish["night"]==57042)
    exposed=coverage_nights(start,finish,raw)
    competitors=held_candidates(start,finish,pool)
    # A reported association under either endpoint label is already known.
    competitors=[t for t in competitors if t["id"] not in features["labels"]]
    best,family=endpoint_family(pair,locations)
    c=held_counts(competitors,family,locations)
    sample_nights=sorted({t["night"] for t in competitors})
    temporal_null=[]
    if len(sample_nights)>=3 and family:
        for dates in permutations(sample_nights):
            if tuple(sample_nights)==dates:
                continue
            reassigned=dict(zip(sample_nights,dates))
            shifted=[]
            for track in competitors:
                new_night=reassigned[track["night"]]
                delay=new_night-track["night"]
                shifted.append(track|dict(night=new_night,t=track["t"]+delay,
                                          observations=[[t+delay,ra,dec] for t,ra,dec in track["observations"]]))
            verdict=held_counts(shifted,family,locations)
            temporal_null.append(dict(original_nights=sample_nights,assigned_nights=dates,
                                      max_035=verdict["max_035"],max_075=verdict["max_075"]))
    return features|dict(temporal_null=temporal_null,coverage_nights=exposed,interior_pool=len(competitors),
                         endpoint_family_count=len(family),best_endpoint_rms_arcsec=best["training_rms_arcsec"])|c


def known_controls(data,pool,raw,locations):
    # Strip label continuity for both the candidate control and the named body.
    tracks=[r|dict(id=f"jan-control-{i}") for i,r in enumerate(data)]
    candidate=run_pair([tracks[0],tracks[-1]],pool+tracks[1:-1],raw,locations)
    bs=defaultdict(list)
    for line in (HERE.parent/"five/bs646.mpc").read_text().splitlines():
        t,ra,dec=read_row(line,{})
        bs[int(t-22/24)].append([t,ra,dec])
    records=[dict(id=f"known-blind-{i}",night=date,station="T09",radec=np.mean(v,axis=0)[1:].tolist(),
                  t=float(np.mean(v,axis=0)[0]),observations=v)
             for i,(date,v) in enumerate(sorted(bs.items()))]
    cataloged=run_pair([records[0],records[-1]],pool+records[1:-1],raw,locations)
    return dict(candidate_positive=candidate,named_control_2015_BS646=cataloged)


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
    published=json.loads((HERE.parent/"joined.json").read_text())["H443133"]["tracks"]
    pool,raw,counts=read_pool(args.snapshot)
    endpoints=list(matched_pairs(pool))
    print(counts,"masked anchors",len(endpoints),flush=True)
    controls=known_controls(published,pool,raw,locations)
    statistics=[]
    for pair in endpoints:
        result=run_pair(pair,pool,raw,locations)
        statistics.append(result)
        if result["max_035"] or result["same_run"]:
            print(result["labels"],result["mjd"],result["coverage_nights"],result["max_035"],result["max_075"],flush=True)
    result=dict(snapshot_sha256=sha,counts=counts,tracklets=len(pool),controls=controls,
                unshifted_real_pairs=statistics)
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
