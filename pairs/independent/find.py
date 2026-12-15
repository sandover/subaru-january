"""Search CFHT and Gemini footprints along frozen H443133 trajectories."""
from collections import defaultdict
import csv
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from io import StringIO
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np

HERE = Path(__file__).resolve().parent
TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
EPOCH = date(1858, 11, 17)
SELECT = """SELECT TOP 500 o.collection,o.observationID,o.instrument_name,o.proposal_id,
 p.productID,p.time_bounds_lower,p.time_exposure,p.energy_bandpassName,p.position_bounds
 FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID
 WHERE o.collection IN ('CFHT','GEMINI','HST') AND p.time_exposure >= 60 AND ("""


def ephemerides():
    paths = defaultdict(list)
    with (HERE.parent / "nearby/paths.csv").open() as f:
        for row in csv.DictReader(f):
            paths[row["utc"][:10]].append([float(row["ra_deg"]), float(row["dec_deg"])])
    later = json.loads((HERE.parents[1] / "extend/h443-frozen.json").read_text())
    for day, xy in zip(later["dates"], later["daily_radec"]):
        if day[:4] not in {"2016", "2017", "2018", "2019"}:
            continue
        paths[day].extend(xy)
    extra = HERE / "extra-calendar.csv"
    if extra.is_file():
        with extra.open() as f:
            for row in csv.DictReader(f):
                paths[row["utc"][:10]].append([float(row["ra_deg"]), float(row["dec_deg"])])
    return paths


def segment(days, paths):
    terms = []
    for day in days:
        points = np.asarray(paths[day])
        ra1, de1 = points.min(axis=0) - 0.045
        ra2, de2 = points.max(axis=0) + 0.045
        t = (date.fromisoformat(day) - EPOCH).days
        polygon = ",".join(f"{x:.5f}" for x in (ra1, de1, ra2, de1, ra2, de2, ra1, de2))
        terms.append(f"(p.time_bounds_lower BETWEEN {t} AND {t+1} AND "
                     f"INTERSECTS(p.position_bounds,POLYGON('ICRS',{polygon}))=1)")
    return terms


def query(days, paths):
    sql = SELECT + " OR ".join(segment(days, paths)) + ")"
    url = TAP + "?" + urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql})
    try:
        with urlopen(url, timeout=24) as reply:
            raw = reply.read().decode()
        if not raw.startswith("collection"):
            raise ValueError(raw[:200])
        rows = list(csv.DictReader(StringIO(raw)))
        return {"days": days, "url": url, "rows": rows}
    except (OSError, ValueError) as exc:
        return {"days": days, "url": url, "error": str(exc)}


def main():
    paths = ephemerides()
    cache = HERE / "archive-results.json"
    old = json.loads(cache.read_text()) if cache.is_file() else []
    valid = [row for row in old if "rows" in row]
    checked = {d for row in valid for d in row["days"]}
    days = sorted(set(paths) - checked)
    groups = [days[i:i+12] for i in range(0, len(days), 12)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = valid + list(pool.map(lambda group: query(group, paths), groups))
    for result in results:
        if result.get("rows") or result.get("error"):
            print(result["days"][0], len(result.get("rows", [])), result.get("error"), flush=True)
    (HERE / "archive-results.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
