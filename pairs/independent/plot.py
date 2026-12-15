"""Compare each frozen OmegaCAM position with an earlier stationary sky image."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

HERE = Path(__file__).resolve().parent
AXIS = np.arange(-21, 21.1, .24)
X, Y = np.meshgrid(AXIS, AXIS)


def stamp(path, sky):
    with fits.open(path) as h:
        hd = next(a for a in h if a.data is not None)
        data = np.squeeze(hd.data.astype(float))
        w = WCS(hd.header, naxis=2)
    ra, dec = sky
    px, py = w.all_world2pix(ra + X / (3600 * np.cos(np.deg2rad(dec))), dec + Y / 3600, 0)
    grid = map_coordinates(data, [py, px], order=1, cval=np.nan)
    smooth = gaussian_filter(grid, 1.3)
    loc = np.nanmedian(smooth)
    sigma = 1.4826 * np.nanmedian(np.abs(smooth - loc))
    return (smooth - loc) / sigma


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("cache", type=Path)
    cache = a.parse_args().cache
    rows = json.loads((HERE / "measurements.json").read_text())["pixel_results"]
    fig, axes = plt.subplots(2, len(rows), figsize=(9, 5), layout="constrained")
    for j, row in enumerate(rows):
        sky = row["world"][0]
        for i, filename in enumerate((row["file"], row["stationary_reference_at_predicted_and_peak"]["file"])):
            ax = axes[i, j]
            img = stamp(cache / filename, sky)
            ax.imshow(img, cmap="gray_r", origin="lower", extent=(-21, 21, -21, 21), vmin=-2, vmax=8)
            ax.scatter(0, 0, ec="#147aa6", fc="none", s=94)
            controls = row["fixed_source_control"]["radec"]
            sx = (controls[0] - sky[0]) * 3600 * np.cos(np.deg2rad(sky[1]))
            sy = (controls[1] - sky[1]) * 3600
            ax.scatter(sx, sy, ec="#ba4b16", fc="none", s=50)
            ax.set(xlim=(-21, 21), ylim=(-21, 21), xticks=(-15, 0, 15), yticks=(-15, 0, 15))
            if i == 0:
                _, _, day, path, *_ = row["file"].split("-")
                ax.set_title(f"Nov {day}, path {path}")
            if j == 0:
                ax.set_ylabel(("2018 science", "Fixed sky")[i] + "\nNorth (arcsec)")
            if i == 1:
                ax.set_xlabel("East (arcsec)")
    fig.savefig(HERE / "vst-comparison.png", dpi=170)


if __name__ == "__main__":
    main()
