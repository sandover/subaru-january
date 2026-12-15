"""Repeat Subaru local-night search allowing two detections over at least 15 minutes."""
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import sys
sys.path.insert(0,'.')
from dynamics import fit,read_row
from screen import screen
from dynamics import sites
from dynamics import fit_tracks,predict,points,rms

print(hashlib.file_digest(open(sys.argv[1],'rb'),'sha256').hexdigest())
locations = sites(Path(sys.argv[2]))
groups = defaultdict(list)
dates = {}
with gzip.open(sys.argv[1],'rt',encoding='ascii',errors='replace') as stream:
    for line in stream:
        line = line.rstrip('\r\n')
        if len(line)!=80 or line[77:]!='T09' or line[14] not in 'CB' or not '2012'<=line[15:19]<='2026':
            continue
        ident = line[:12].strip()
        if ident:
            t,x,y = read_row(line,dates)
            groups[ident,int(t-22/24)].append((t,x,y,line))
tracks = []
for (ident,night),rows in groups.items():
    if len(rows)>=2 and (result:=fit(rows, minimum=2)):
        tracks.append(dict(station='T09',id=ident,night=night,**result))
print(sum(len(t["observations"])==2 for t in tracks), "two-point groups",flush=True)
print('local nights',len(groups),len(tracks),flush=True)
counts,links,valid = screen(sorted(tracks,key=lambda v:v['t']),locations)
results = []
for item in links:
    rows = [valid[i] for i in item['indices']]
    ids = tuple(t['id'] for t in rows)
    if len(set(ids))<2:
        continue
    orbit = fit_tracks(rows,locations,(item['radius_au'],30,75))
    r = dict(sizes=[len(x['observations']) for x in rows],ids=ids,joint=orbit['rms_arcsec'])
    if r['joint']<=1:
        endpoints = fit_tracks([rows[0],rows[2]],locations,(26,40,60,95,150,195))
        r['middle'] = rms(predict(endpoints,points([rows[1]]),locations))
        if r['middle']<=.75:
            print(ids,r,flush=True)
            r.update(tracklets=rows,orbit=orbit)
    results.append(r)
Path('pairs/results.json').write_text(json.dumps(dict(counts=counts,results=results),indent=2)+'\n')
