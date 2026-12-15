"""Join overlapping triples, test every omitted night, and check observation identities."""
import json
from pathlib import Path
import sys
sys.path.insert(0,'.')
from dynamics import points, fit_tracks, predict, rms, sites


base=Path('pairs')
solutions=json.loads((base/'results.json').read_text())['results']
groups=[]
for entry in solutions:
    if 'orbit' not in entry or 2 not in entry['sizes']:
        continue
    group={(r['id'],r['night']):r for r in entry['tracklets']}
    for existing in groups[:]:
        if len(group.keys()&existing.keys())>=2:
            group.update(existing)
            groups.remove(existing)
    groups.append(group)
for candidate in json.loads((base/'full.json').read_text())['candidates']:
    seed = candidate['training']
    keys = {(r['id'],r['night']) for r in seed}
    group = next(g for g in groups if keys <= g.keys())
    extra = candidate['held_fourth']
    group[extra['id'],extra['night']] = extra
station_file=Path('perturbations/site.txt')
locations=sites(station_file)
output={}
for group in groups:
    tracks=sorted(group.values(),key=lambda t:t['t'])
    def fit(rows):
        return fit_tracks(rows,locations,(26,35,40,50,60,75,95,150,195))
    joint=fit(tracks)
    checks=[]
    for i,row in enumerate(tracks):
        solution=fit(tracks[:i]+tracks[i+1:])
        error=predict(solution,points([row]),locations)
        checks.append(dict(id=row['id'],night=row['night'],rms=rms(error),max=float(max(error))))
    name=tracks[0]['id']
    output[name]=dict(tracks=tracks,fit=joint,omitted=checks)
    print(name,len(tracks),len(points(tracks)),joint['rms_arcsec'],joint['heliocentric_au'],[round(x['rms'],3) for x in checks],flush=True)
(base/'joined.json').write_text(json.dumps({'H443133':output['H443133']},indent=2)+'\n')
