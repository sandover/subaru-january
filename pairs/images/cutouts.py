from astropy.io import fits
def detector_header(values):
    return fits.Header((key, value) for key, value in values.items() if key not in ("", "COMMENT", "HISTORY"))
