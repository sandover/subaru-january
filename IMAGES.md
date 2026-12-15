# Does the light move with the predicted object?

**The [stationary sky test](MOTION.md) supports motion on January 17 and weakens the case for the extra January 21 pair alone.** The earlier template comparison follows. Visits 19706 and 19720 span 37 minutes. Both have positive residual light. Their joint score drops from 5.71 to 1.67 at a fixed midpoint and to −0.27 with the times swapped. No comparable offset out of 120 scored as high. The more permissive mask gives 5.81. Two other measurements that night helped fit the path. These are conditional checks on an existing night, with no new positions added to the fit.

![Individual Subaru residuals with circles centered on predictions](images.png)

| January 2015 UTC | Usable / covering | Moving | Fixed | Reversed | Interpretation |
|---|---:|---:|---:|---:|---|
| 16 z | 3/4 | 8.58 | 4.64 | 4.63 | Visit 17978 has bad or interpolated pixels. |
| 17 i | 0/5 | — | — | — | All five predicted centers carry NOT_DEBLENDED. Inspect before using this night for precision astrometry. |
| 19 z | 4/5 | 5.91 | 4.86 | 3.17 | Extra visit 18850 scores only 2.22 on its own. |
| 20 g | 4/4 | 12.51 | 11.46 | 8.11 | Stationary light competes. |
| 21 i | 4/4 | 12.67 | 1.07 | 1.53 | Includes the two additional visits above. |
| 27 Y | 1/3 | 0.67 | — | — | Only 22624 passes. Visit 22640 lacks data and 22656 has crosstalk. Relaxing masks gives 0.90 from two visits. |

[All January scores](images.json)

## An earlier prediction failed

The [plan](PLAN.md) specified three planetary trajectories and a two-filter test on November 18, 2014. Ten g and ten Y exposures cover the field. Two trajectories score 0.59 and −0.17 jointly. Only one g image is usable for the other trajectory. The best fixed midpoint scores 2.18. Of 246 translations valid for all three paths, 152 tied or beat the strongest available moving score. [Per-frame, alternating halves and controls](november.json)

The estimated five-scatter g depths of 27.25 and 27.51 are deeper than the reported January g median of 25.95. A steady point source at either exact prediction should have been easier to see under this model. The depth assumes a 0.7″ Gaussian image. Seeing, trailing, brightness variation and orbit uncertainty matter. We cannot exclude the whole orbit family or claim a new date. The [wider grid](OTHER-DATES.md) reached two distinct narrowband visits in April 2016. Neither date supplies a recovery.

## How to repeat it

I used Subaru Telescope images processed by the [HSC-SSP collaboration, NAOJ and partners](https://hsc-release.mtk.nao.ac.jp/doc/index.php/acknowledging-hsc__pdr3/). Use the [PDR3 single-visit requests and downloaded tar hashes](warps.tsv) in order. Access may require sign-in and regenerated archives can differ in packaging. Use the returned tar files as arguments A through H below. The archive hosts the full images.

```sh
python masks.py A B C D E F
python images.py A B C D E F
python images.py --sensitivity A B C D E F
python november.py G H
```

[January predictions](coverage.csv) and [all-season intersections](seasons.csv) suffice for the image tests. To regenerate the geometry, pass a gzipped PDR3 deep revised frame table to coverage.py and seasons.py separately. Use the first 16 columns of coverage.csv including all four detector corners, UTC starts and visit numbers. The COSMOS extract used here had 172,260 rows for 1,676 visits, SHA-256 ba8e89923912236da3399ffe7e227dc8d28a949c8a6cfbd03756b3c30d73cb95. The exact full query is unavailable here. The footprint test approximates edges by lines and samples 277 solar trajectories. The seasonal test adds three planetary trajectories. Neither guarantees complete coverage.

I scaled resampled images to magnitude zero point 27.5, required positive finite variance and excluded flagged pixels except detection flags. I subtracted a median of other qualifying visits in the same archive and sampled the narrow minus broad Gaussian response at fixed positions. January uses the tabulated seeing and 0.168″ pixels. I matched submitted times within three seconds and combined visits by signal response relative to local noise. The [mask audit](masks.json) and [alternative](sensitivity.json) show the effect of allowing more flags and reducing the minimum comparison count from 100 to 40.

Scores use nearby translations and 1.4826 times their median absolute deviation. November standardizes each frame and each band separately, then sums bands divided by √2. Its comparison searches also maximize over the three paths. Gaussian injections estimate linear response at the predicted pixel phase. January recovery counts apply that response to displaced noise samples. These tests hold noise fixed, share pixels and omit the original selection process. They cannot give a survey-wide false-positive rate. Independent centroids, realistic moving-source injections and a search over the wider uncertainty region remain open.
