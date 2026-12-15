# Independent OmegaCAM images of the January 2015 trail

**Two previously untested nights overlap paths for H443133. Neither shows a convincing source.** The best November 24, 2018 stamp reaches (i=24.14) at five local background scatters. The median measurement in the January Subaru trail is (i=24.6). At that brightness, artificial sources clear the detection cut in only 12 of 133 comparison positions even in the best stamp. The November test leaves the trail open. [Five-night Subaru evidence](../README.md) · [Independent image measurements](measurements.json)

## What the images show

I used the three previously frozen fits with residuals below 0.25″ to predict the object's position in the original 2018 observations. ESO links each night to a calibrated KiDS i2 image made from five 240 s exposures. I checked all ten native detector headers and measured the calibrated pixels. On November 20 one path falls inside at least one native image. On November 24 the three paths fall inside four or five exposures each. The calibrated images follow fixed sky, so the point model spreads its light along the expected 0.70–0.79″ trail over the exposure sequence. It fits a local sky level and slope when measuring the flux.

| Date and path | Native images in footprint | Score at path | Best score within 2.4″ | Local five-scatter depth | Artificial (i=24.6) measurements above threshold |
|---|---:|---:|---:|---:|---:|
| November 20, path 1 | 1 | +0.10 | +2.35 | 22.82 | 0/131 |
| November 24, path 0 | 5 | −1.52 | +1.91 | 23.66 | 2/133 |
| November 24, path 1 | 4 | +0.28 | +2.02 | 23.92 | 2/133 |
| November 24, path 2 | 5 | +2.15 | +3.43 | 24.14 | 12/133 |

For the three November 24 paths I measured the same sky in a separate (i)-band visit on 2015 December 8. I used a Legacy Survey (i) image for the November 20 path. Each comparison recovers a nearby fixed star in both images. No nearby positive peak in the target windows clears the search threshold. To estimate depth, I added the fitted point model's expected response to comparison apertures measured from the surrounding pixels. The counts use those nearby apertures and do not measure sky-wide completeness. [Side-by-side image comparison](vst-comparison.png) · [Original exposures and cutout URLs](vst-pixels.json) · [KiDS DR5](https://kids.strw.leidenuniv.nl/DR5/index.php) · [Legacy Surveys](https://www.legacysurvey.org/)

## Archive coverage

The Canadian Astronomy Data Centre returned no CFHT, Gemini or Hubble footprint match in 1,037 tested calendar days. The searches use the nearby 277-trial family around discovery and three tight paths at the other dates, from November 2013 through May 2019 in the tested seasons. ESO's raw metadata returned 218 broad matches, including the OmegaCAM exposures above and 2014 infrared pointings near COSMOS. The 18 usable native headers among twenty targeted UltraVISTA checks all miss. The closest gap measures 1,289 native pixels. Two headers omit usable WCS. Sky boxes can overstate the coverage of a mosaic. [CADC requests](archive-results.json) · [ESO raw frames](eso-raw-results.json) · [UltraVISTA native footprint checks](vista-headers.json)

NOIRLab points to one additional 133 s DECam (g) exposure on 2016 December 29, indexed within 0.016° of the frozen paths. Two pipeline versions refer to the same exposure. Its native detector requests timed out across both versions. The December date adds metadata coverage and no pixel measurement. Earlier searches for 2014 January and 2015 December also timed out. [NOIRLab search log](noirlab-results.json) · [December exposure requests](december-measurements.json)

## Repeat the check

From the repository root, run `python -B pairs/independent/prepare_dates.py`. From this directory run `python -B find.py`, `python -B eso.py --raw`, `python -B vst.py CACHE`, `python -B near_vista.py CACHE` `python -B measure.py CACHE` and `python -B plot.py CACHE`. Run `python -B noirlab.py` and `python -B december.py CACHE` to retry the separate Blanco query and chip downloads. The November 20 reference is the successful request with that date in [the Legacy cutout manifest](stationary-reference.json). The scripts use Astropy, NumPy, SciPy and Requests.
