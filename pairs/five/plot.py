"""Plot reported sky positions and the effect of omitting a whole night."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

base=Path(__file__).resolve().parent
item=json.loads((base.parent/'joined.json').read_text())['H443133']
times=[16,17,19,20,21]
colors=['#155077','#155077','#155077','#ce5422','#155077']
start=np.array(item['tracks'][0]['radec'])
fig,(ax,bars)=plt.subplots(2,1,figsize=(10,7.5),gridspec_kw={'height_ratios':[1.7,1]})
fig.subplots_adjust(left=.11,right=.96,bottom=.13,top=.81,hspace=.69)
ink='#132e40'
fig.text(.06,.93,'Could these 17 sightings belong to one world?',size=20,weight='bold',color=ink)
fig.text(.06,.877,'Subaru telescope    /    January 2015    /    Each point marks a public position measurement.',size=12,color=ink)
for i,(t,c,r) in enumerate(zip(times,colors,item['tracks'])):
    v=np.array(r['observations'])[:,1:]
    x,y=((v-start)*[-3600*np.cos(np.radians(start[1])),3600]).T
    ax.scatter(x,y,color=c,s=35)
    ax.annotate('Jan '+str(t),(np.mean(x),np.mean(y)),xytext=(0,13),textcoords='offset points',ha='center',weight='bold',color=c)
ax.set(xlim=(-30,365),ylim=(-5,46),xlabel='Westward motion in arcseconds',ylabel='Northward motion\nin arcseconds')
ax.set_title('The last night had only two sightings, so our original search skipped it.',loc='left',color=ink,pad=10)
err=[r['rms'] for r in item['omitted']]
bars.bar(range(5),err,color=colors,width=.58)
for i,e in enumerate(err):
    bars.text(i,e+.012,f'{e:.2f}″',ha='center',color=ink,weight='bold')
bars.set(xticks=range(5),xticklabels=['Jan '+str(t) for t in times],ylim=(0,.42),ylabel='Typical miss\nin arcseconds')
bars.set_title('Hide each night in turn. How close do the other four come to predicting it?',loc='left',color=ink,pad=8)
for a in (ax,bars):
    a.spines[['top','right']].set_visible(False)
    a.grid(axis='y',alpha=.18)
    a.tick_params(colors=ink)
fig.text(.06,.035,'January 20 emerged in a separate search around the first orbit. All five nights informed the final selection.',size=10,color=ink)
fig.savefig(base/'trail.png',dpi=150)
