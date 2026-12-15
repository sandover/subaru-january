"""Photometry at frozen paths in same-night OmegaCAM i2 science pixels."""
import argparse
import csv
from html import unescape
import json
from pathlib import Path
import re
import warnings

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter

HERE = Path(__file__).resolve().parent
warnings.filterwarnings("ignore", category=FITSFixedWarning)


def forecast():
    with (HERE / "extra-calendar.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["utc"].startswith("2018-11")]
    out = {}
    for state in sorted({int(r["state_index"]) for r in rows}):
        selected = [r for r in rows if int(r["state_index"]) == state]
        t = Time([r["utc"] for r in selected]).mjd
        sky = np.array([[float(r["ra_deg"]), float(r["dec_deg"])] for r in selected])
        out[state] = (t, sky)
    return out


def position(path, times):
    return np.column_stack([np.interp(times, path[0], path[1][:, i]) for i in (0, 1)])


def detector_coverage(cache, tracks):
    raw = json.loads((HERE / "eso-raw-results.json").read_text())
    rows = [r for b in raw for r in b.get("possible", []) if r["date"].startswith("2018-11")]
    tests = []
    for row in rows:
        base = cache / (row["dp_id"] + ".html")
        if not base.is_file():
            continue
        text = unescape(base.read_text())
        token = re.findall(r"<pre>(.*?)</pre>", text, flags=re.I | re.S)
        cards = token[0].strip().splitlines()
        indices = [0] + [j + 1 for j, x in enumerate(cards) if x.strip() == "END"]
        t = float(row["t_min"]) + float(row["t_exptime"]) / 172800
        checks = [[] for _ in tracks]
        for j, k in zip(indices[1:], indices[2:]):
            h = fits.Header.fromstring("\n".join(cards[j:k]), sep="\n")
            if "CTYPE1" not in h:
                continue
            wcs = WCS(h, naxis=2)
            for i, path in tracks.items():
                x, y = wcs.all_world2pix(position(path, [t]), 0)[0]
                if 48 < x < h["NAXIS1"] - 48 and 50 < y < h["NAXIS2"] - 50:
                    checks[i].append({"chip": h["EXTNAME"], "x": float(x), "y": float(y)})
        tests.append({"raw_id": row["dp_id"], "filter": row["filter_path"], "positions": checks})
    return tests


def forced(im, x, y, centers, sigma):
    xi, yi = round(x), round(y)
    d = 14
    ys = np.arange(yi - d, yi + d + 1)
    xs = np.arange(xi - d, xi + d + 1)
    if xs[0] < 0 or xs[-1] >= im.shape[1] or ys[0] < 0 or ys[-1] >= im.shape[0]:
        return np.nan
    gx, gy = np.meshgrid(xs, ys)
    data = im[ys[:, None], xs]
    profile = np.mean([np.exp(-((gx - x - dx)**2 + (gy - y - dy)**2) / (2 * sigma**2))
                       for dx, dy in centers], axis=0) / (2 * np.pi * sigma**2)
    local = np.hypot(gx - x, gy - y) <= 12
    valid = np.isfinite(data) & local & (data != 0)
    if valid.sum() < 0.95 * local.sum():
        return np.nan
    vector = np.column_stack([profile[valid], np.ones(valid.sum()), gx[valid] - x, gy[valid] - y])
    return float(np.linalg.lstsq(vector, data[valid], rcond=None)[0][0])


def inspect(file, path, reference=None):
    with fits.open(file) as f:
        h, im = f[0].header, f[0].data.astype(float)
    w = WCS(h)
    times = np.linspace(h["MJD-OBS"], h["MJD-END"], 5)
    sky = position(path, times)
    trail = w.all_world2pix(sky, 0)
    x, y = trail.mean(axis=0)
    center = trail - [x, y]
    sigma = h["PSF_FWHM"] / (2.355 * .20)
    zero = h["PHOTZP"]
    compare = []
    for rad in range(27, 127, 15):
        angle = np.linspace(0, 2 * np.pi, 19, endpoint=False) + rad * .02
        compare.extend(forced(im, x + rad * np.cos(a), y + rad * np.sin(a), center, sigma) for a in angle)
    compare = np.array(compare)
    compare = compare[np.isfinite(compare)]
    med = np.median(compare)
    noise = 1.4826 * np.median(abs(compare - med))
    target = forced(im, x, y, center, sigma)
    neighborhood = []
    for dx in range(-12, 13):
        for dy in range(-12, 13):
            if np.hypot(dx, dy) <= 12:
                neighborhood.append((forced(im, x + dx, y + dy, center, sigma), dx, dy))
    val, dx, dy = max((a for a in neighborhood if np.isfinite(a[0])), default=(np.nan, 0, 0))
    world = w.all_pix2world([[x, y], [x+dx, y+dy]], 0)
    planted = []
    for mag in (23.5, 24, 24.6, 25):
        planted.append({"mag": mag, "recovered_of": len(compare),
                        "above_five": int(np.sum((compare - med + 10**(.4 * (zero - mag))) >= 5 * noise))})
    out = dict(file=file.name, world=world.tolist(), mjd=times.tolist(), field_depth=h["ABMAGLIM"],
               target_score=(target - med) / noise, brightest_nearby_score=(val - med) / noise,
               brightest_offset_arcsec=[float(dx * .20), float(dy * .20)],
               flux_ab=target, fit_depth=zero - 2.5 * np.log10(5 * noise), planted=planted,
               trail_arcsec=float(np.linalg.norm(trail[-1] - trail[0]) * .20))
    if reference is not None and reference.is_file():
        with fits.open(reference) as f:
            ref_hdu = next(h for h in f if h.data is not None)
            ref, wh = np.squeeze(ref_hdu.data.astype(float)), WCS(ref_hdu.header, naxis=2)
        if ref.ndim == 2:
            pixels = wh.all_world2pix(world, 0)
            reference_values = []
            for px, py in pixels:
                sample = [forced(ref, px + 20 * np.cos(a), py + 20 * np.sin(a), [[0, 0]], 2.1)
                          for a in np.linspace(0, 2 * np.pi, 25, endpoint=False)]
                signal = forced(ref, px, py, [[0, 0]], 2.1)
                noise_ref = 1.4826 * np.nanmedian(np.abs(sample - np.nanmedian(sample)))
                reference_values.append(float((signal - np.nanmedian(sample)) / noise_ref))
            out["stationary_reference_at_predicted_and_peak"] = {"file": reference.name, "scatters": reference_values}
            # A nearby real image star checks coordinate alignment and photometry.
            smooth = gaussian_filter(im, sigma) - gaussian_filter(im, max(4 * sigma, 10))
            yy, xx = np.indices(im.shape)
            radius = np.hypot(xx - x, yy - y)
            candidates = (smooth == maximum_filter(smooth, size=9)) & (radius > 35) & (radius < 150)
            top = np.column_stack(np.where(candidates))[np.argsort(smooth[candidates])[-12:]]
            points = []
            for ny, nx in top:
                flux = forced(im, nx, ny, [[0, 0]], sigma)
                if np.isfinite(flux) and flux > 15 * noise:
                    points.append((flux, [nx, ny]))
            if points:
                strong, xy = max(points, key=lambda p: p[0])
                known_radec = w.all_pix2world([xy], 0)[0]
                rx, ry = wh.all_world2pix([known_radec], 0)[0]
                values = [forced(ref, rx + 22 * np.cos(a), ry + 22 * np.sin(a), [[0, 0]], 2.1)
                          for a in np.linspace(0, 2 * np.pi, 24, endpoint=False)]
                floor = np.nanmedian(values)
                fit = forced(ref, rx, ry, [[0, 0]], 2.1)
                score = (fit - floor) / (1.4826 * np.nanmedian(abs(values - floor)))
                if np.isfinite(score):
                    out["fixed_source_control"] = {"radec": known_radec.tolist(), "science_scatters": strong / noise,
                                                   "reference_scatters": float(score)}
    return out


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("cache", type=Path)
    cache = a.parse_args().cache
    paths = forecast()
    results = []
    for path in sorted(cache.glob("2018-*-science.fits")):
        index = int(path.name.split("-")[3])
        ref = Path(str(path).replace("-science.fits", "-stationary.fits"))
        if not ref.exists():
            ref = Path(str(path).replace("-science.fits", "-legacy.fits"))
        results.append(inspect(path, paths[index], ref))
    record = {"pixel_results": results, "native_detector_coverage": detector_coverage(cache, paths)}
    (HERE / "measurements.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    for row in results:
        print(row["file"], row["target_score"], row["brightest_nearby_score"], row["fit_depth"], flush=True)


if __name__ == "__main__":
    main()
