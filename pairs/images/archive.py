"""Find public January 2015 images near the five-night H443133 trail."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import requests

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from ssois import URL as SSOIS, elements

DATES=("2015-01-01","2015-02-01")
NOIRLAB="https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000"
MAST="https://mast.stsci.edu/api/v0/invoke"
ESO="https://archive.eso.org/tap_obs/sync"
RA,DEC=149.45,1.393


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    args=parser.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    fit=json.loads((HERE.parent/"joined.json").read_text())["H443133"]["fit"]
    orbit=elements(fit)
    options=dict(lang="en",search="orbel",**orbit,epoch1=DATES[0],epoch2=DATES[1],
                 eellipse=60,eunits="arcseconds",extres="no",xyres="no")
    noirspec=dict(outfields=("md5sum archive_filename caldat DATE-OBS instrument proc_type prod_type "
                              "proposal ra_center dec_center exposure ifilter FWHM EXPNUM release_date").split(),
                  search=[["caldat","2015-01-01","2015-02-02"],["ra_center",147.,152.],["dec_center",-1.,4.],
                          ["instrument","decam"],["prod_type","image"],["proc_type","instcal"]])
    mars=dict(service="Mast.Caom.Filtered.Position",params=dict(columns="*",position=f"{RA}, {DEC}, 0.4",
             filters=[dict(paramName="obs_collection",values=["HST"]),
                       dict(paramName="t_min",values=[dict(min=57023,max=57054)])]),
             format="json",pagesize=1000,page=1)
    esofilters=("SELECT TOP 500 obs_id,dp_id,instrument_name,s_ra,s_dec,t_min,t_exptime,dataproduct_type "
                "FROM ivoa.ObsCore WHERE t_min BETWEEN 57023 AND 57054 AND "
                "s_ra BETWEEN 148 AND 151 AND s_dec BETWEEN 0 AND 3")
    requests_to_make={
        "ssois-all.html":("GET",SSOIS,dict(params=options)),
        "ssois-cfht.html":("GET",SSOIS,dict(params={**options,"telinst":"CFHT/MegaCam","extres":"yes","xyres":"yes"})),
        "noirlab.json":("POST",NOIRLAB,dict(json=noirspec)),
        "mast.json":("POST",MAST,dict(data={"request":json.dumps(mars)})),
        "eso.csv":("GET",ESO,dict(params={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":esofilters})),
    }
    def call(item):
        name,(method,url,params)=item
        path=args.cache/name
        if path.exists() and name.startswith("ssois-"):
            return name,dict(http=200,url=url,parameters=params,bytes=path.stat().st_size)
        try:
            response=requests.request(method,url,timeout=75,**params)
            path.write_bytes(response.content)
            return name,dict(http=response.status_code,url=url,parameters=params,bytes=len(response.content))
        except requests.RequestException as error:
            return name,dict(url=url,parameters=params,error=str(error))
    with ThreadPoolExecutor(max_workers=5) as pool:
        manifest=dict(pool.map(call,requests_to_make.items()))
    (HERE/"queries.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print({n:r.get("http") for n,r in manifest.items()},flush=True)


if __name__=="__main__":
    main()
