"""Get small calibrated KiDS pixel stamps at the three frozen 2018 paths."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
SODA = "https://dataportal.eso.org/dataPortal/soda/sync"
DAL = "https://archive.eso.org/datalink/links"
HDR = "https://archive.eso.org/hdr?DpId="
PILOT = {
    "2018-11-20": "OMEGA.2018-11-20T07:44:51.442",
    "2018-11-24": "OMEGA.2018-11-24T08:01:53.206",
}


def get(url, wait=20):
    with urlopen(url, timeout=wait) as response:
        return response.read()


def products(dp):
    root = ET.fromstring(get(DAL + "?" + urlencode({"ID": dp})))
    return [[field.text for field in row] for row in root.findall(".//{*}TR")]


def download(day, name, data_product, xy, cache, radius=0.015):
    url = SODA + "?" + urlencode({"ID": f"ivo://eso.org/ID?{data_product}",
                                  "CIRCLE": f"{xy[0]:.8f} {xy[1]:.8f} {radius}"})
    path = cache / f"{day}-{name}.fits"
    try:
        if not path.exists():
            raw = get(url, 28)
            if not raw.startswith(b"SIMPLE"):
                raise ValueError("non-FITS cutout")
            path.write_bytes(raw)
        return dict(url=url, file=path.name, bytes=path.stat().st_size)
    except (OSError, ValueError) as exc:
        return dict(url=url, error=str(exc))


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("cache", type=Path)
    settings = a.parse_args()
    cache = settings.cache
    cache.mkdir(exist_ok=True, parents=True)
    coords = {day: [] for day in PILOT}
    with (HERE / "extra-calendar.csv").open() as f:
        for row in csv.DictReader(f):
            day = row["utc"][:10]
            if day in coords:
                coords[day].append((float(row["ra_deg"]), float(row["dec_deg"])))
    archive = json.loads((HERE / "eso-raw-results.json").read_text())
    headers = [r["dp_id"] for result in archive for r in result.get("possible", [])
               if r["date"] in coords and r["instrument_name"] == "OMEGACAM"]

    def header(dp):
        try:
            raw = get(HDR + dp)
            (cache / (dp + ".html")).write_bytes(raw)
            return dict(url=HDR + dp, complete=b"NAXIS1" in raw, bytes=len(raw))
        except OSError as exc:
            return dict(url=HDR + dp, error=str(exc))

    records = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        future_headers = {dp: pool.submit(header, dp) for dp in headers}
        for day, dp in PILOT.items():
            try:
                lineage = products(dp)
                derived = next(row for row in lineage if row[4] == "#derivation" and row[9] == "SCIENCE.IMAGE")
                product = derived[1].split("/")[-1]
                full = products(product)
                auxiliaries = {row[9]: row[1].split("/")[-1] for row in full
                               if row[4] == "#auxiliary" and row[1]}
                jobs = [(i, xy, label, file) for i, xy in enumerate(coords[day])
                        for label, file in [("science", product), *auxiliaries.items()]]
                fetched = list(pool.map(lambda z: download(day, f"{z[0]}-{z[2]}", z[3], z[1], cache), jobs))
                records[day] = {"raw_selected": dp, "lineage": full,
                                "science_image": product, "frozen_sky": coords[day], "cutouts": fetched}
                print(day, derived[8], [(q.get("bytes"), q.get("error")) for q in fetched], flush=True)
            except (OSError, ValueError, StopIteration) as exc:
                records[day] = {"raw_selected": dp, "error": str(exc)}
        records["native_header_requests"] = {dp: q.result() for dp, q in future_headers.items()}
        records["older_same_sky_i1"] = list(pool.map(
            lambda point: download("2018-11-24", f"{point[0]}-stationary", "ADP.2024-12-16T08:02:33.081",
                                   point[1], cache),
            enumerate(coords["2018-11-24"])))
    (HERE / "vst-pixels.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
