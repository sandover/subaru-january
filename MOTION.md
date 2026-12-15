# Testing motion with the sky fitted separately

## Decisions before the new fit

The original scores and reported observations have been inspected. This is a retrospective stress test. Use January 16, 17, 19, 20 and 21 at the fixed pixel coordinates in masks.json. Exclude frames with bad, saturated, interpolated, cosmic-ray, edge, crosstalk or missing central pixels. Allow the segmentation flag NOT_DEBLENDED on January 17 only for this diagnostic. Also test the two additional January 21 images separately.

Smooth the images to the same stellar width. Subtract their temporal mean at each pixel. This fits arbitrary stationary light, including blended neighbors. Apply the same subtraction to a moving Gaussian point model. Test all permutations of positions among times with the same background model and compare to offset tracks. Repeat with broader smoothing and split the five January 17 images by early and late visits. Include artificial sources. Treat motion as persuasive here only if the signal is positive, stronger than every other ordering and every valid offset among at least 100 trials, with the sign unchanged after broader smoothing. A failed test leaves that night unresolved.

## Expanded comparison field

The first field left 39 usable translations on January 17 and 96 on January 21. Before scoring larger fields, retain the same filters, thresholds and pixel spacing and use only offsets outside the inner 100 pixels along at least one axis. Extend to ±216 pixels in both dimensions in the 42″ half-width images. The target pixels are shared with the first pass. Only the surrounding comparison region is new.
