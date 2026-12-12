"""Generate the comparison from both finely resolved launches and the saved grid."""
import json
from pathlib import Path
import runpy

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE=Path(__file__).resolve().parent
data=json.loads((HERE/'results.json').read_text())
evolve=runpy.run_path(str(HERE/'evolve.py'))['evolve']
ink='#112B40'
soft='#465F70'
green='#006D68'
amber='#B34917'
slate='#4E6279'
mpl.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'font.size':11,
                     'axes.labelcolor':soft,'axes.spines.top':False,'axes.spines.right':False,
                     'xtick.color':soft,'ytick.color':soft,'axes.edgecolor':'#B9CBD2','pdf.fonttype':42})
fig=plt.figure(figsize=(11,8))
def label(x,y,t,size=11,color=ink,**kw):
    fig.text(x,y,t,fontsize=size,color=color,**kw)

label(.07,.945,'HDBLAST     /     RECEIVER DYNAMICS                                        12 DECEMBER 2026',10,green,weight='bold')
label(.07,.877,'Two shells turn. Only one keeps expanding.',24,weight='bold')
label(.07,.828,'Same heating rate, different source vibrations. The curves nearly coincide at first.',13,soft)
ax=fig.add_axes([.105,.452,.825,.312])
ax.set_axisbelow(True)
ax.grid(axis='y',color='#DBE4E6',linewidth=.8)
for f,color in [(1,green),(0,amber)]:
    row=data[f'32768-{f}-1']
    history=[]
    sol=evolve(row['tail'],row['rate'],trace=history)
    keep=[h for h in history if h['t']<=40 and h['a']<5.45]
    ax.plot([h['t'] for h in keep],[h['a'] for h in keep],lw=2.8,color=color,
            ls='-' if f else (0,(4,1.5)))
    for st in ('turn','stop','lock'):
        if st in sol['events']:
            a=sol['events'][st]
            ax.scatter(a['t'],a['a'],s=37,c=color,edgecolor='white',zorder=4)
ax.set(xlim=(0,40.3),ylim=(4.28,5.25),ylabel='Shell radius',xlabel='Time after the pulse cut  (model units)')
ax.text(3.7,4.389,'Both turn near 4.56',fontsize=10)
ax.text(25.0,5.089,'Mixture 1   /   still expanding at 5,000',color=green,weight='bold')
ax.text(28.8,4.845,'Mixture 0   /   peaks at 4.77',color=amber,weight='bold',ha='center')
ax.annotate('Contraction cannot reverse here',xy=(39.68,4.34),xytext=(37.8,4.34),ha='right',
            color=amber,fontsize=10,arrowprops=dict(arrowstyle='-',color=amber))
label(.07,.338,'What happens at other heating rates?',15,weight='bold')
label(.07,.302,'A higher rate means a shorter delay. The last column uses instantaneous heating.',11,soft)
grid=fig.add_axes([.18,.128,.759,.147])
grid.set(xlim=(0,8),ylim=(0,2.73))
grid.axis('off')
palette={'locked':('No turn',slate),'recollapsed':('Brief turn',amber),'expanded':('Expands',green)}
for i,rate in enumerate(['0.01','0.03','0.1','0.3','1','3','10','control']):
    grid.text(i+.5,2.26,'Instant' if rate=='control' else rate,ha='center',fontsize=11,weight='bold')
    for f in (0,1):
        key=f'8192-{f}-{rate}'
        title,c=palette[data[key]['adjust_mass']['outcome']]
        y=1.05-f
        grid.add_patch(FancyBboxPatch((i+.014,y),.972,.91,boxstyle='round,pad=0,rounding_size=0.05',fc=c,ec='none'))
        grid.text(i+.5,y+.45,title,ha='center',va='center',color='white',size=10,weight='bold')
        if i==0:
            grid.text(-.13,y+.45,f'Mixture {f}',ha='right',va='center',weight='bold')
label(.07,.077,'“Expands” means through time 5,000. All 16 simulations use pre-existing sources and a contracting shell.',10,soft)
label(.07,.046,'Top panel uses 32,768 pulse steps at rate 1. Table uses 8,192 steps. No astronomical observations were used.',10,soft)
fig.savefig(HERE/'comparison.png',dpi=150)
fig.savefig(HERE/'brief.pdf',metadata={'Title':'HDblast | A turn and a lasting expansion','CreationDate':None})
