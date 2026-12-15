from pathlib import Path
import tempfile
import warnings
from urllib.request import urlopen

from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS

ARCHIVE = "https://astroarchive.noirlab.edu/api/retrieve"
def verify(path, expnum, detector):
    with fits.open(path, memmap=True) as hdus:
        if len(hdus) != 2 or hdus[0].header.get("EXPNUM") != expnum or hdus[1].name != detector:
            raise ValueError(f"unexpected FITS subset for {expnum} {detector}")
        info = hdus[1].fileinfo()
        if path.stat().st_size != info["datLoc"] + info["datSpan"]:
            raise ValueError(f"wrong FITS subset size for {expnum} {detector}")


def fetch(directory, row, index, detector):
    expnum = row["EXPNUM"]
    target = directory / f"{expnum}-{detector}.fits.fz"
    if target.exists():
        verify(target, expnum, detector)
        return target.name, "cached"
    url = f"{ARCHIVE}/{row['md5sum']}/?hdus={index}"
    for attempt in range(3):
        with tempfile.NamedTemporaryFile(dir=directory, prefix=f"{expnum}-{detector}.") as partial:
            try:
                with urlopen(url, timeout=45) as response:
                    if "subset." not in response.headers.get("Content-Disposition", ""):
                        raise ValueError("archive returned a whole mosaic")
                    for block in iter(lambda: response.read(1024 * 1024), b""):
                        partial.write(block)
                partial.flush()
                verify(Path(partial.name), expnum, detector)
                if not target.exists():
                    target.hardlink_to(partial.name)
                return target.name, "downloaded"
            except (OSError, ValueError) as error:
                print(f"{target.name}: attempt {attempt + 1}: {error}", flush=True)
    return target.name, "failed"
