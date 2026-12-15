"""Check unused NOIRLab deep-image observing seasons against frozen paths."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
import json
from pathlib import Path
import requests

import numpy as np

from find import ephemerides

HERE = Path(__file__).resolve().parent
QUERY = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000"
FIELDS = "md5sum archive_filename caldat DATE-OBS proposal ra_center dec_center exposure ifilter EXPNUM release_date".split()


def search(item, paths):
    month, days = item
    coords = np.concatenate([paths[d] for d in days])
    lo, hi = coords.min(axis=0) - 1.3, coords.max(axis=0) + 1.3
    first = (datetime.fromisoformat(days[0]) - timedelta(days=1)).date().isoformat()
    args = dict(outfields=FIELDS, search=[
        ["caldat", first, days[-1]], ["ra_center", lo[0], hi[0]], ["dec_center", lo[1], hi[1]],
        ["instrument", "decam"], ["prod_type", "image"], ["proc_type", "instcal"], ["exposure", 110, 5000],
    ])
    out = {"month": month, "request": args}
    try:
        with requests.post(QUERY, json=args, timeout=22) as response:
            response.raise_for_status()
            rows = response.json()[1:]
    except (requests.RequestException, ValueError) as e:
        return dict(out, error=str(e))
    keep = []
    for row in rows:
        try:
            day = row["DATE-OBS"][:10]
            d = np.asarray(paths[day])
            ra, dec = [float(row[k]) for k in ("ra_center", "dec_center")]
        except (KeyError, TypeError, ValueError):
            continue
        separation = np.min(np.hypot((d[:, 0]-ra) * np.cos(np.deg2rad(dec)), d[:, 1]-dec))
        limit = 1.15
        if separation <= limit:
            keep.append(dict(row, date=day, footprint_center_distance=float(separation)))
    return dict(out, raw_rows=len(rows), possible=keep)


def main():
    paths = ephemerides()
    months = defaultdict(list)
    for day in sorted(paths):
        if day < "2015-01-01" or day.startswith("2015-1") or int(day[5:7]) >= 11:
            months[day[:7]].append(day)
    with ThreadPoolExecutor(max_workers=3) as thread:
        results = list(thread.map(lambda item: search(item, paths), months.items()))
    print([(r["month"], r.get("raw_rows"), len(r.get("possible", [])), r.get("error")) for r in results])
    (HERE / "noirlab-results.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
