# Independent January images miss most of the Subaru path

**No independent image confirms the January trail.** DECam covers part of the compatible orbit family on January 7, but its usable detector edge reaches a best local depth of r 23.80 and z 23.88. The Subaru measurements are mostly 24.3 to 25.5. The deeper exposures on January 13 and February 1 miss all 582 tested orbit solutions. [DECam measurements and sensitivity](edge-results.json)

## Detector coverage

The archive search at first returned hundreds of products. Those rows include multiple products from the same exposure, and the search uses a broad camera footprint. I checked the native detector WCS for the best fit and 582 compatible trajectories. The positions use the original exposure midpoints and an observer at Cerro Tololo, Paranal, or Haleakalā as appropriate. [Search parameters](queries.json) · [Sampled orbit family](../five/families.json)

| Archive and night | Native image result |
|---|---|
| DECam, January 7 | The best fit misses the detector. Some compatible paths pass within 27 pixels of N29's edge. I used 14 usable exposures to test 120 unique solutions in at least two exposures in one band. |
| DECam, January 13 | Twenty r, i and z exposures. Every compatible path misses every detector. The closest approach to any chip is 157 pixels, about 41″. |
| DECam, February 1 | Eighteen r, i and z exposures. Native WCS misses all tested paths. |
| Pan-STARRS1, January 2 | Four 45 s i warps place the predicted family inside the requested cutouts. All pixels in each 480 × 480 cutout are blank. |
| VISTA, January 16 | Three sampled 120 s Y pawprints span 07:45–08:53 UTC. The closest predicted position misses the detector by at least 2,370 pixels. Other Y frames, H and J were not tested at detector level. |
| CFHT and Hubble, January | The CADC CFHT path search yields no exposures. A MAST Hubble search in a 0.4° cone also returns no January products. |

[January 7 detector headers and native files](coverage-2015-01-07.json) · [January 13 footprints](coverage-2015-01-13.json) · [February 1 footprints](coverage-2015-02-01.json) · [VISTA and Pan-STARRS image checks](other-footprints.json)

## Effective depth in the January 7 pixels

I fit a compact source and local constant at each available position. I required a seven-pixel detector margin and at least eight comparison positions on the same detector row. Per-frame zeropoints and comparison fluxes set the weighted scale across exposures. The brightness test adds the expected response of a Gaussian source of each trial magnitude to the measured comparison apertures. The reported scatter measures the local background and neighboring sources in real pixels. Overlapping orbit paths and apertures make their scores dependent.

| Filter | Orbit paths with at least two usable images | Median local 5σ | Best local 5σ | Strongest score |
|---|---:|---:|---:|---:|
| r | 82 | 23.09 | 23.80 | +3.11 |
| i | 15 | 22.09 | 23.07 | +0.25 |
| z | 120 | 23.13 | 23.88 | +2.75 |

The strongest r path has one positive and two negative measurements. The strongest z path has one of each. These are different orbit paths. At their positions, only 20% of local r comparisons and 5% of local z comparisons clear the five-scatter threshold with a planted 24.2 source. At 24.5 the fractions fall to 15% and 5%. The tested edge leaves most compatible paths unchecked and would miss most sources at the recorded Subaru brightness. [Per-path measurements and sensitivity](edge-results.json)

## Reproduce

Run with NumPy, SciPy, Astropy, Pillow and requests. The January 7 script downloads only the DECam detectors that intersect at least one sampled path. The other DECam passes use archive headers. [CADC moving object archive](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/documentation.html) · [NOIRLab archive](https://astroarchive.noirlab.edu/)

```sh
python -B archive.py CACHE
python -B pixels.py CACHE --dates 2015-01-07
python -B pixels.py CACHE --dates 2015-01-13 --headers-only
python -B pixels.py CACHE --dates 2015-02-01 --headers-only
python -B edge.py CACHE
```

For `other.py CACHE`, download the three ESO IDs and name them as in the JSON. Use the Pan-STARRS fitscut service with RA 149.716°, Dec +1.381°, a 480-pixel stamp and the four January 2 warps in the same JSON. [Original ESO raw file](https://dataportal.eso.org/dataPortal/file/VCAM.2015-01-16T08:20:56.127) · [Pan-STARRS warp cutout example](https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra=149.716&dec=1.381&size=480&format=fits&red=%2Frings.v3.skycell%2F1359%2F030%2Frings.v3.skycell.1359.030.wrp.i.57024_53507.fits) · [Other observatories' measurements](other-footprints.json)
