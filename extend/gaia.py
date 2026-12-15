"""Fetch Gaia DR3 reference positions in the original Blanco detector footprint."""
import json
from pathlib import Path
import requests

HERE=Path(__file__).resolve().parent
URL='https://gea.esac.esa.int/tap-server/tap/sync'
QUERY="""SELECT TOP 2500 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag
FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',150.26,0.28,0.24))
AND phot_g_mean_mag BETWEEN 15 AND 20.5"""
params=dict(LANG='ADQL',REQUEST='doQuery',FORMAT='csv',QUERY=QUERY)
r=requests.get(URL,params=params,timeout=30)
r.raise_for_status()
(HERE/'march-gaia.csv').write_text(r.text)
(HERE/'march-gaia-query.json').write_text(json.dumps(dict(url=r.url,query=QUERY),indent=2)+'\n')
print(len(r.text.splitlines())-1)
