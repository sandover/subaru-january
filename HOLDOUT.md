# A test with the whole night omitted

These images and the original measurements have been inspected. To limit position tuning, freeze a separate orbit for each January night using only measurements from the other four nights. Use all eligible visits, including the additional January 21 pair as a separate test. Keep the same photometric cuts and smoothing as the primary stationary sky test. Compare the forecast with all time permutations and a fixed grid of translations at eight-pixel intervals, excluding the central 24 pixels. Use the larger i images.

Separately extract all positive residual peaks above three field scatters on each exposure after subtracting the fitted sky, without passing predicted positions to the peak finder. Compare each nearest peak to its withheld forecast. Require at least two such peaks within 0.6″ for corroboration from individual frames. These peaks can be biased by subtracting the moving source from itself and are unsuitable for filing. Test the same match count at translated forecasts. Report failures and masked predictions.

## Result

**January 16 and 21 pass the individual peak check.** The two additional January 21 peaks lie 0.482″ and 0.207″ from the withheld predictions when the stationary sky is estimated from all four images. When using only that pair to estimate the sky, one peak falls outside the cut. Closely spaced images can subtract real moving light from one another. The January 17 sequence favors motion collectively but lacks clean individual positions in four of the five exposures.

| Jan 2015 | Peaks within 0.6″ | Offsets matching that count or better | Motion score | Offsets tying or beating motion |
|---|---:|---:|---:|---:|
| 16 | 3/3 | 0/244 | 7.92 | 1/249 |
| 17 | 1/5 | 14/316 | 8.58 | 0/353 |
| 19 | 1/4 | 5/297 | 2.94 | 1/301 |
| 20 | 1/4 | 0/216 | 5.01 | 0/218 |
| 21 | 4/4 | 0/1,359 | 8.12 | 0/1,425 |
| 21 additional pair only | 1/2 | 14/1,846 | 4.03 | 2/1,865 |

The chronological sequence scored highest of all permutations within each row. Each row uses its own common sky, width, support and scale. The two offset counts differ because peak matching requires valid interpolated comparison pixels and the motion score tests interpolated filter weights. No offset or ordering rank is a survey probability.

Run `python holdout.py A I C D J` using the [manifest](warps.tsv) in that order. The [output](holdout.json) includes the fits, peak lists in zero-based pixels with local scores, nearest sky coordinates and all order scores. Each fit omits the test night. Its position comes from the inventory midpoint, T09 geometry and solar gravity. The [stationary sky filter](MOTION.md) uses the fixed cutouts and masks. Peak selection searches the entire common valid region using a seven-pixel square maximum filter before comparing distances. Exposure selection and the field centers still depend on the original candidate. No peak entered the fit.
