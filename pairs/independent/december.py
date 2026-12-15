"""Check the independent 2016 December DECam science frame at frozen paths."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
import requests

from measure import forced

HERE = Path(__file__).resolve().parent
SIA = "https://astroarchive.noirlab.edu/api/sia/vohdu"
BASE = "https://astroarchive.noirlab.edu/api/retrieve/"
SCIENCE = {
    "6a8ea22adf71eece4f12000a5e6bf8dc",
    "2856badaa6ba968d6d80168fe1c0a0b5",
}


def query(sky):
    params = {"POS": ",".join(f"{x:.8f}" for x in sky), "SIZE": ".016", "VERB": "3", "format": "json"}
    try:
        r = requests.get(SIA, params=params, timeout=18)
        r.raise_for_status()
        data = r.content
        if data.startswith(b"\x1f\x8b"):
            data = gzip.decompress(data)
        matches = [row for row in json.loads(data)[1:] if row["md5sum"] in SCIENCE]
        return {"sky": sky, "url": r.url, "matches": matches}
    except (ValueError, requests.RequestException) as exc:
        return {"sky": sky, "parameters": params, "matches": [], "error": str(exc)}


def pixels(row, index, cache, sky_points):
    url = BASE + row["md5sum"] + f"/?hdus=0,{index}"
    p = cache / f"dec-{row['md5sum']}-{index}.fits.fz"
    try:
        if not p.exists():
            response = requests.get(url, timeout=19)
            response.raise_for_status()
            if not response.content.startswith(b"SIMPLE"):
                raise ValueError("response is not a FITS file")
            p.write_bytes(response.content)
        results = []
        with fits.open(p) as f:
            primary = f[0].header
            for h in f[1:]:
                x, y = WCS(h.header, naxis=2).all_world2pix(sky_points, 0).T
                data = h.data.astype(float)
                sigma = h.header.get("FWHM", 4.5) / 2.355
                for k, (px, py) in enumerate(zip(x, y)):
                    ny, nx = data.shape
                    if min(px, py, nx - px, ny - py) <= 15:
                        continue
                    test = forced(data, px, py, [[0, 0]], sigma)
                    comparison = [forced(data, px + a * np.cos(t), py + a * np.sin(t), [[0, 0]], sigma)
                                  for a in (23, 35, 48, 63) for t in np.linspace(0, 2*np.pi, 24, endpoint=False)]
                    med = np.nanmedian(comparison)
                    noise = 1.4826 * np.nanmedian(abs(comparison - med))
                    zero = h.header.get("MAGZERO", primary.get("MAGZERO"))
                    results.append(dict(state_index=k, xy=[float(px),float(py)], detector=h.header.get("EXTNAME"),
                                        score=float((test - med) / noise), g_limit=float(zero - 2.5*np.log10(5*noise))
                                        if zero is not None else None, MAGZERO=zero))
        return {"url": url, "file": p.name, "tested": results}
    except (OSError, ValueError, requests.RequestException) as exc:
        return {"url": url, "error": str(exc)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    cache = parser.parse_args().cache
    archive = json.loads((HERE / "noirlab-results.json").read_text())
    source = next(r for q in archive for r in q.get("possible", []) if r["md5sum"] in SCIENCE)
    time = Time(source["DATE-OBS"]).mjd + source["exposure"] / 172800
    with (HERE / "extra-calendar.csv").open() as f:
        raw = [r for r in csv.DictReader(f) if "2016-12-2" in r["utc"] and int(r["utc"][8:10]) >= 27]
    sky = []
    for i in range(3):
        r = [a for a in raw if int(a["state_index"]) == i]
        t = Time([a["utc"] for a in r]).mjd
        sky.append([float(np.interp(time, t, [float(a[field]) for a in r])) for field in ("ra_deg", "dec_deg")])
    with ThreadPoolExecutor(max_workers=4) as pool:
        index = list(pool.map(query, sky))
        targets = {(r["md5sum"], r["hdu_idx"]+1): r for q in index for r in q["matches"]}
        # The alternate reprocessing shares the exposure and detector index.
        # Native WCS still controls whether any point lies on a returned chip.
        for _, number in list(targets):
            for digest in SCIENCE:
                targets.setdefault((digest, number), {"md5sum": digest})
        results = list(pool.map(lambda arg: pixels(arg[1], arg[0][1], cache, sky), targets.items()))
    print(results, flush=True)
    (HERE / "december-measurements.json").write_text(json.dumps({"sky": sky, "index": index, "pixels": results},
                                                                indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
