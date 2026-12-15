"""Compare same-run catalogued Subaru bodies with the January five-night trail."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np
import requests

HERE = Path(__file__).resolve().parent
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
NEAR_RUN = ["2015 "+part for part in ["BC627","BC630","BD630","BE627","BJ641","BK641","BL641",
            "BM641","BO641","BP641","BQ626","BQ646","BR626","BR643",
            "BR646","BS646","BT646","BW629","BX641"]]
TERAI = ["2013 QO95","2014 QS441","2014 TU85","2014 WZ509"]


def trajectory():
    candidate=json.loads((HERE.parent/"joined.json").read_text())["H443133"]
    rows=sorted([dict(id=night["id"],mjd=o[0],ra=o[1],dec=o[2],
                      day=Time(o[0],format="mjd",scale="utc").isot[:10])
                 for night in candidate["tracks"] for o in night["observations"]],key=lambda p:p["mjd"])
    return rows


def retrieve(name, rows, cache):
    output=cache/(name.split()[-1]+".json")
    if not output.exists():
        query=dict(format="json",COMMAND=f"'DES={name};'",CENTER="'T09@399'",
                   EPHEM_TYPE="'OBSERVER'",TLIST_TYPE="'JD'",TIME_TYPE="'UT'",CSV_FORMAT="'YES'",
                   ANG_FORMAT="'DEG'",TIME_DIGITS="'FRACSEC'",QUANTITIES="'1,3'",
                   TLIST=" ".join(f"'{r['mjd']+2400000.5:.9f}'" for r in rows))
        response=requests.get(HORIZONS,params=query,timeout=25)
        response.raise_for_status()
        output.write_text(json.dumps(dict(name=name,query=query,result=response.json()),indent=2)+"\n")
    return json.loads(output.read_text())


def parse(answer, rows):
    text=answer["result"].get("result","")
    if "$$SOE" not in text:
        return dict(error=answer["result"].get("error",text[:200]))
    lines=text.split("$$SOE",1)[1].split("$$EOE",1)[0].strip().splitlines()
    values=np.array([[float(v) for v in line.split(",")[3:7]] for line in lines])
    if len(values)!=len(rows):
        raise ValueError("Horizons output does not match the requested epochs")
    predicted=SkyCoord(values[:,0],values[:,1],unit="deg")
    measured=SkyCoord([r["ra"] for r in rows],[r["dec"] for r in rows],unit="deg")
    distance=measured.separation(predicted).arcsec
    result=dict(minimum_arcsec=float(distance.min()), median_arcsec=float(np.median(distance)),
                observations=[dict(**row,predicted_ra=coords[0],predicted_dec=coords[1],
                                  predicted_east_arcsec_hr=coords[2],predicted_north_arcsec_hr=coords[3],
                                  separation_arcsec=d) for row,coords,d in zip(rows,values,distance,strict=True)])
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    args=parser.parse_args()
    cache=args.cache
    cache.mkdir(parents=True,exist_ok=True)
    rows=trajectory()
    def evaluate(name):
        try:
            answer=retrieve(name,rows,cache)
            result=parse(answer,rows)
        except requests.RequestException as exc:
            result=dict(error=f"Horizons HTTP {exc.response.status_code}" if exc.response is not None else str(exc))
        print(name,result.get("minimum_arcsec",result.get("error")),flush=True)
        return (name,result)
    with ThreadPoolExecutor(max_workers=2) as workers:
        results=dict(workers.map(evaluate,NEAR_RUN+TERAI))
    (HERE/"matched.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    with (HERE/"matches.csv").open("w") as stream:
        writer=csv.writer(stream)
        writer.writerow(["object","min_separation_arcsec","median_separation_arcsec","predicted_east_arcsec_hr","predicted_north_arcsec_hr","through_jan_nights"])
        for name,result in sorted(results.items(),key=lambda pair:pair[1].get("minimum_arcsec",np.inf)):
            dates=[r["day"] for r in result.get("observations",[])]
            if dates:
                i=len(dates)//2
                row=result["observations"][i]
                writer.writerow([name,result["minimum_arcsec"],result["median_arcsec"],
                                 row["predicted_east_arcsec_hr"],row["predicted_north_arcsec_hr"],len(set(dates))])
            else:
                writer.writerow([name,"","","","",result["error"]])


if __name__=="__main__":
    main()
