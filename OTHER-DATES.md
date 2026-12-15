# Testing the wider orbit family

I propagated all 277 saved states with planetary gravity to the 20 November 2014 and two April 2016 exposures in the seasonal intersection table. The earlier description counted six April visits in error. There are 22 state–visit rows for 17 states in the solar screen, but only two distinct exposures, 67798 and 68312. Only states 78–82 reach both dates on that screen.

Before inspecting April pixels, use the five shared states, 42″ half-width NB0921 images centered at (149.064836, 0.663912) and (149.043596, 0.675394) in degrees. Fit only the frozen positions. Require two unmasked positive scores above three, joint score above five, and a win against at least 100 translated searches with the same five-path selection. Check nearby stationary light on comparison dates. No viable reference or an edge mask means no confirmation. Singletons cannot establish a return.

For the previously inspected November field, test every propagated state within 15″ along each coordinate of the cutout center across all visits. Use the same mask, median template and width as the first analysis. Require six valid frames per band, score above three in each, combined above five, beating stationary and reversed controls and all translations. Report control coverage and limit any claim to the tested region.
