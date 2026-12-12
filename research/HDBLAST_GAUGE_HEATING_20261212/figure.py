"""Rebuild the English one-page summary (requires matplotlib)."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
db = json.loads((HERE/'results.json').read_text())
lookup = {(mix,row['delta'],row['K']):row for mix in (0,1)
          for row in db['runs'][f'16384-{mix}-main']['rows']}
ink, slate = '#10283D','#3F5667'
colors = {'–':'#E4E9EB','S':'#F9D6A2','P':'#0D706C','R':'#9E4255'}
fig = plt.figure(figsize=(11,8.5),facecolor='#FAF9F6')
ax = fig.add_axes([0,0,1,1], xlim=(0,1100),ylim=(0,850))
ax.set_axis_off()


def label(x,y,s,size=11,c=ink,bold=False,ha='left'):
    ax.text(x,y,s,fontsize=size,color=c,weight='bold' if bold else 'normal',
            ha=ha,va='center',fontfamily='DejaVu Sans')


def tile(x,y,key,w=59,h=33):
    ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0,rounding_size=4',
                                facecolor=colors[key],edgecolor='none'))
    label(x,y,key,11,'white' if key in ('P','R') else ink,True,'center')


label(45,807,'H D B L A S T     /     T H E O R Y    &    S I M U L A T I O N',9,'#0D706C',True)
label(1055,807,'12 DECEMBER 2026',9,slate,True,'right')
label(45,751,'Can a little heat help a shrinking universe expand?',22,ink,True)
label(45,705,'After a pulse, we converted a fraction of a moving field’s kinetic energy into a hot gas. We then varied',12)
label(45,681,'how strongly the gas slowed the field. In this model, the gas heats up as the field loses energy.',12)
label(45,621,'SEED',9,slate,True)
label(162,621,'PULSE',9,slate,True,'center')
label(230,621,'HEATING STRENGTH  K     /     selected values, uneven spacing',9,slate,True)
ks=[0,100,450,500,550,600,625,650,675,700,1000,3000,10000]
for j,k in enumerate(ks):
    label(249+64*j,589,f'{k:,}',10,ink,True,'center')
for i,d in enumerate([1e-6,.0001,.01]):
    y=549-i*87
    label(45,y-19,['0.0001%','0.01%','1%'][i],11,ink,True)
    for mix in (0,1):
        yy=y-38*mix
        label(162,yy,str(mix),11,slate,True,'center')
        for j,k in enumerate(ks):
            r=lookup[mix,d,k]
            tile(249+64*j,yy,'P' if r['screen'] else ('S' if r['outcome']=='end' else '–'))
for x,key,txt in [(60,'–','Kept shrinking'),(270,'S','Expanded, too small'),(537,'P','Passed size and radiation tests')]:
    tile(x,285,key,31,25)
    label(x+25,285,txt,10)
label(45,235,'Four more tests',12,ink,True)
label(45,207,'With no heat, both shells kept shrinking. At K = 100,000 with a 1% seed, both fields turned back before',11)
label(45,186,'clearing the barrier. Those two runs stop at that point. Later attempts remain open.',11)
ax.add_patch(Rectangle((0,0),1100,150,color=ink))
label(45,120,'The hard part is making the first hot particles.',14,'white',True)
label(45,89,'The heating law needs an existing bath. The simplest periodic field also gives too little friction at the',11,'white')
label(45,68,'chosen physical scale. The 41 passes in 82 selected cases are conditional examples, with no odds attached.',11,'white')
label(45,27,'Test at time 5,000   /   ≥99% radiation   /   full visible conversion   /   50 µm benchmark',9,'#ADDDDA')
label(1055,27,'doi.org/10.5281/zenodo.25132061',9,'#ADDDDA',True,'right')
fig.savefig(HERE/'brief.pdf',metadata={'CreationDate':None,'Title':'Can thermal friction help a contracting shell expand?'})
fig.savefig(HERE/'outcomes.png',dpi=155)
