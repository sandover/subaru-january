# A new Blanco test of the January 2015 Subaru trail

**Seven original DECam exposures on March 9, 2016 UTC show no matching point on the tested H443133 paths.** The best calibrated test uses three 280 s i exposures. It reaches i = 24.10 at the nominal path and gives +1.78 local background scatters. A displaced comparison gives +1.84. At the object's Subaru median i = 24.6, the available Blanco i stack could miss a real source. Only one of twelve nearby Gaussian plants at i = 24.5 crosses the five-scatter threshold. [Original-image measurements](march-gaia-results.json) · [Five-night Subaru trail](../pairs/README.md)

| Band | Exposure | Nominal moving | Fixed midpoint | Local 5σ depth |
| --- | ---: | ---: | ---: | ---: |
| r | 3 × 250 s | +0.89σ | +0.76σ | Header lacks a zeropoint |
| i | 3 × 280 s | +1.78σ | +1.26σ | 24.10 |
| z | 1 × 300 s | −0.49σ | −0.27σ | 22.75 |

We projected three tight planetary fits and 168 earlier trial states whose Subaru astrometric fits came within 0.30″ RMS. Planetary propagation moves each state to the middle of each exposure, including light time and the Blanco site. Original S6 WCS places 15 of the 171 states far enough inside the same detector for local measurements, including all three tight planetary fits. Across the full available r-through-z sequence the nominal position moves about 2″. The entire planned four-band sequence would span about 3.5″. The brightest moving statistic over those 15 states is +1.95σ in uncalibrated r and +1.79σ in i. The incomplete detector coverage and limited depth leave a later recovery open. [Frozen paths](march-paths.json) · [Native detector requests](march-chips.json) · [Additional original-frame retrieval](march-extra-chips.json)

## Independent image controls

Affine registration to Gaia DR3 reduces the median residual of roughly 38–40 held-out stars per exposure to 0.032–0.042″. The Gaia correction changes the nominal i score by 0.03σ. The image centers of real asteroids 2001 UC212 and 2001 XJ8 move 9.2″ and 8.5″ across the early and late i exposures. Those vectors agree with the SkyBoT predicted changes to 0.37″ and 0.26″. Their absolute SkyBoT offsets reach about 2–4″ and exceed the Gaia residual, so we use the asteroids to test motion. The controls are brighter than H443133 by several magnitudes. The planted apertures give the faint-source check. [Gaia query](march-gaia-query.json) · [Asteroid movements](march-controls.json) · [SkyBoT](https://ssp.imcce.fr/webservices/skybot/)

## Archive windows

The public archive search returned 202 distinct calibrated exposures of at least 100 s from January–April across 2016–2026. Nineteen images approached at least one of the three tightly fitting paths within 1.14° of the camera center. Seventeen belong to 2016 and two to 2017. Fourteen of the 2016 exposures come from one Chilean night, March 8. The native positional index supplied four i chips and one z chip. Three of the i chips gave complete files. Direct retrieval from the same detector provided all three r frames. The remaining z requests timed out. This screen uses three discrete paths to find dates. It does not exhaust all possible positions across seasons. [Annual searches and camera matches](h443-archive.json) · [NOIRLab SIA documentation](https://docs.astropy.org/projects/astroquery/en/stable/noirlab/noirlab.html)

## Reproduce

Run from the repository root with Python, NumPy, Astropy, SciPy and requests. The two saved SkyBoT responses preserve the control predictions at their exact exposure midpoints.

```sh
python -B extend/h443.py
python -B extend/archive.py CACHE
python -B extend/chips.py CACHE
python -B extend/extra_chips.py CACHE
python -B extend/gaia.py
python -B extend/test_march.py CACHE --gaia
python -B extend/moving_controls.py CACHE
```
