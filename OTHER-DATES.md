# Testing the wider orbit family

I propagated all 277 saved states with planetary gravity to the 20 November 2014 and two April 2016 exposures in the seasonal intersection table. The earlier description counted six April visits in error. There are 22 state–visit rows for 17 states in the solar screen, but only two distinct exposures, 67798 and 68312. Only states 78–82 reach both dates on that screen.

Before inspecting April pixels, use the five shared states, 42″ half-width NB0921 images centered at (149.064836, 0.663912) and (149.043596, 0.675394) in degrees. Fit only the frozen positions. Require two unmasked positive scores above three, joint score above five, and a win against at least 100 translated searches with the same five-path selection. Check nearby stationary light on comparison dates. No viable reference or an edge mask means no confirmation. Singletons cannot establish a return.

For the previously inspected November field, test every propagated state within 15″ along each coordinate of the cutout center across all visits. Use the same mask, median template and width as the first analysis. Require six valid frames per band, score above three in each, combined above five, beating stationary and reversed controls and all translations. Report control coverage and limit any claim to the tested region.

## Results

The full grid includes four more November visits at the field edges than the 20 used by the tight predictions. The [forecast table](wider.csv) therefore has 277 × 26 rows. Eight trajectories fit the 15″ November box. Seven have sufficient coverage in both bands. The best joint score is 1.63 and 66/177 translated searches do at least as well. Most sampled states lie outside these cutouts.

In April the nominal detector outlines overstate usable coverage. The April 9 image has only one alternative reference above the coverage cut. No predicted position survives the subtraction and masks. April 11 has no qualifying reference. Three positions have raw scores with a maximum of 1.93. No trajectory passes on both dates. The narrow filter and missing data preclude a useful brightness constraint.

Run `python wider.py` then `python field.py G H K L` with November g, November Y and the April 9 and 11 archives in [the manifest](warps.tsv). [Scores, masks and archive digests](field.json) include the fractions of usable pixels. The wider grid uses the original states with planetary forces added during propagation. I did not refit each state. The planetary interpolation grid includes the reference epoch even if every requested date precedes it.

I used the same masks as images.py, and only comparison visits with at least 100 seconds and over 5% usable pixels. The November median excludes all 24 candidate visits. I assumed stellar widths of 0.7″ in November and 0.8″ in April. Standardize each frame and stack by the displaced median and scaled median absolute deviation. Compare the two-band sum divided by √2 to the maximum over the same seven usable paths at each fully covered offset. The grid spacing is eight pixels and the exclusion radius is 30 pixels. The April scores without a reference are diagnostics only.
