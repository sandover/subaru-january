# Testing motion with the sky fitted separately

## Decisions before the new fit

The original scores and reported observations have been inspected. This is a retrospective stress test. Use January 16, 17, 19, 20 and 21 at the fixed pixel coordinates in masks.json. Exclude frames with bad, saturated, interpolated, cosmic-ray, edge, crosstalk or missing central pixels. Allow the segmentation flag NOT_DEBLENDED on January 17 only for this diagnostic. Also test the two additional January 21 images separately.

Smooth the images to the same stellar width. Subtract their temporal mean at each pixel. This fits arbitrary stationary light, including blended neighbors. Apply the same subtraction to a moving Gaussian point model. Test all permutations of positions among times with the same background model and compare to offset tracks. Repeat with broader smoothing and split the five January 17 images by early and late visits. Include artificial sources. Treat motion as persuasive here only if the signal is positive, stronger than every other ordering and every valid offset among at least 100 trials, with the sign unchanged after broader smoothing. A failed test leaves that night unresolved.

## Expanded comparison field

The first field left 39 usable translations on January 17 and 96 on January 21. Before scoring larger fields, retain the same filters, thresholds and pixel spacing and use only offsets outside the inner 100 pixels along at least one axis. Extend to ±216 pixels in both dimensions in the 42″ half-width images. The target pixels are shared with the first pass. Only the surrounding comparison region is new.

## What survived

**January 17 shows evidence of motion even after fitting the stationary sky.** All 119 other time orders scored lower. None of 296 outer translations reached the moving score of 8.14, and none of 186 did under stronger smoothing. Each half is positive. Three of 935 and two of 1,338 offsets respectively scored at least as high for the two halves. A moving source can coexist with a blend. Keep the original measurement flags and do not use this test as a new centroid measurement.

| January 2015 | Original score | Offsets at least as high | Outer score | Outer offsets at least as high |
|---|---:|---:|---:|---:|
| 16 | 8.14 | 0/248 | — | — |
| 17 | 7.76 | 0/39 | 8.14 | 0/296 |
| 19 | 2.97 | 1/300 | — | — |
| 20 | 5.05 | 0/218 | — | — |
| 21, all four | 7.71 | 0/96 | 7.89 | 0/1,221 |
| 21, additional pair | 3.81 | 0/156 | 3.73 | 2/1,573 |

January 19 fails the offset rule. The two additional January 21 exposures are less decisive under this model than under the earlier median-template test. Two outer offsets beat the pair, and the broader smoothing failed the valid-pixel requirement for both January 21 tests. January 16 and 20 favor motion but nearby sources could still bias the centers. These data cannot give a survey-wide chance probability.

### Repeat the measurement

Run `python motion.py A B C D E I J` with the first five January archives and the two larger i archives from [the manifest](warps.tsv). The script checks the original archive digests. If repackaging changes a digest, verify the underlying visits and masks before updating it. [Inner measurements](motion.json) · [Outer measurements](outer.json)

The filter combines seeing matching and point-source sampling in one Gaussian convolution. For a common width w and native width s the kernel width is √(2w²−s²). I used 1.05 and 1.30 times the broadest native width in each group and required at least 98% valid filter mass for every tested time and position. The temporal mean at each sampled position gives the stationary component. I summed the remaining signal along each possible order and scaled by 1.4826 times the median absolute deviation of the translated sums. The two fields rescale the same target using different backgrounds. The tests assume Gaussian profiles, uniform photometric calibration and no significant registration error.

Injecting the predicted Gaussian response at the observed pixel phases into the outer January 17 scores, 292/296 simulated sources at i = 24.6 win against all other orders and the strongest original offset. This linear approximation shares backgrounds, holds noise fixed and ignores spatial changes in the profile. The controls reuse pixels. A high rank supports the direction of motion and cannot establish priority or a new object.
