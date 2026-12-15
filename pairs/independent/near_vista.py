"""Verify whether the closest UltraVISTA pawprints actually cover H443133."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from html import unescape
import json
from pathlib import Path
import re
import sys

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from find import ephemerides
from vst import get, HDR

HERE = Path(__file__).resolve().parent
cache = Path(sys.argv[1])
archive = json.loads((HERE / "eso-raw-results.json").read_text())
paths = ephemerides()
groups = defaultdict(list)
for batch in archive:
    for row in batch.get("possible", []):
        if row["instrument_name"] == "VIRCAM":
            groups[(row["date"], row["filter_path"])].append(row)


def project(row):
    u = HDR + row["dp_id"]
    try:
        path = cache / (row["dp_id"] + ".html")
        if not path.exists():
            path.write_bytes(get(u))
        html = unescape(path.read_text())
        body = re.findall(r"<pre>(.*?)</pre>", html, flags=re.I | re.S)[0]
        cards = body.strip().splitlines()
        ends = [0] + [i+1 for i, card in enumerate(cards) if card.strip() == "END"]
        sky = np.asarray(paths[row["date"]])
        closest = np.inf
        for lo, hi in zip(ends[1:], ends[2:]):
            hdr = fits.Header.fromstring("\n".join(cards[lo:hi]), sep="\n")
            if "CTYPE1" not in hdr:
                continue
            x, y = WCS(hdr).all_world2pix(sky, 0, quiet=True).T
            dx = np.maximum(np.maximum(-x, x-hdr["NAXIS1"]+1), 0)
            dy = np.maximum(np.maximum(-y, y-hdr["NAXIS2"]+1), 0)
            closest = min(closest, float(np.hypot(dx, dy).min()))
        if not np.isfinite(closest):
            raise ValueError("no extension has a WCS")
        return row | {"header_url": u, "nearest_detector_miss_px": closest}
    except (OSError, ValueError, IndexError) as exc:
        return row | {"header_url": u, "error": str(exc)}


targets = [r for group in groups.values()
           for r in sorted(group, key=lambda r: r["coarse_detector_distance_deg"])[:2]]
with ThreadPoolExecutor(max_workers=4) as pool:
    results = list(pool.map(project, targets))
for row in results:
    print(row["dp_id"], row["filter_path"], row.get("nearest_detector_miss_px"), row.get("error"), flush=True)
(HERE / "vista-headers.json").write_text(json.dumps(results, indent=2) + "\n")
