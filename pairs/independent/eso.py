"""Test public OmegaCAM and VLT image positions against H443133."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import io
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np

from find import date, EPOCH, ephemerides

HERE = Path(__file__).resolve().parent
TAP = "https://archive.eso.org/tap_obs/sync"
CAMERAS = {"OMEGACAM": 0.72, "VIRCAM": 0.68, "FORS2": 0.09, "FORS1": 0.09,
           "HAWKI": 0.10, "MUSE": 0.019, "VIMOS": 0.2, "WFI": 0.39}


def get(item, paths, raw_products=False):
    year, days = item
    lo, hi = np.concatenate([paths[d] for d in days]).min(axis=0), np.concatenate([paths[d] for d in days]).max(axis=0)
    cameras = ",".join(f"'{k}'" for k in CAMERAS)
    t0, t1 = [(date.fromisoformat(d) - EPOCH).days for d in (days[0], days[-1])]
    sql = f"""SELECT TOP 18000 obs_id,dp_id,instrument_name,s_ra,s_dec,t_min,t_max,t_exptime,
               dataproduct_type,obs_collection FROM ivoa.ObsCore WHERE t_min BETWEEN {t0} AND {t1+1}
               AND instrument_name IN ({cameras}) AND t_exptime>=100
               AND s_ra BETWEEN {lo[0]-1:.4f} AND {hi[0]+1:.4f}
               AND s_dec BETWEEN {lo[1]-1:.4f} AND {hi[1]+1:.4f}"""
    if raw_products:
        sql = f"""SELECT TOP 18000 ob_id as obs_id,dp_id,instrument as instrument_name,ra as s_ra,
                 dec as s_dec,mjd_obs as t_min,exposure as t_exptime,dp_tech as dataproduct_type,
                 prog_id,filter_path,object as target FROM dbo.raw WHERE mjd_obs BETWEEN {t0} AND {t1+1}
                 AND instrument IN ({cameras}) AND exposure>=100 AND dp_cat='SCIENCE'
                 AND ra BETWEEN {lo[0]-1:.4f} AND {hi[0]+1:.4f}
                 AND dec BETWEEN {lo[1]-1:.4f} AND {hi[1]+1:.4f}"""
    url = TAP + "?" + urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql})
    output = {"year": year, "url": url}
    try:
        with urlopen(url, timeout=40) as response:
            raw = response.read().decode()
        if not raw.startswith("obs_id"):
            raise ValueError(raw[:260])
        rows = list(csv.DictReader(io.StringIO(raw)))
    except (OSError, ValueError) as err:
        return dict(output, error=str(err))
    keep = []
    for row in rows:
        d = str(EPOCH.fromordinal(EPOCH.toordinal() + int(float(row["t_min"]))))
        points = np.array(paths.get(d, []))
        if not len(points):
            continue
        ra, dec = [float(row[k]) for k in ("s_ra", "s_dec")]
        distance = np.min(np.hypot((points[:, 0] - ra) * np.cos(np.deg2rad(dec)), points[:, 1] - dec))
        if distance <= CAMERAS[row["instrument_name"].upper()] + 0.06:
            keep.append(dict(row, date=d, coarse_detector_distance_deg=float(distance)))
    return dict(output, rows=len(rows), possible=keep)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", action="store_true")
    options = cli.parse_args()
    paths = ephemerides()
    groups = {year: sorted(d for d in paths if d.startswith(year)) for year in sorted({d[:4] for d in paths})}
    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(lambda z: get(z, paths, options.raw), groups.items()))
    print([(r["year"], r.get("rows"), len(r.get("possible", [])), r.get("error")) for r in results])
    (HERE / ("eso-raw-results.json" if options.raw else "eso-results.json")).write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
