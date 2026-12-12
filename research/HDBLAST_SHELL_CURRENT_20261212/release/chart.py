from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt

root=Path(__file__).resolve().parent
d=json.loads((root/'extend.json').read_text())
old=json.loads((root/'feedback.json').read_text())['runs']['8']['main']
navy,muted,teal,rust='#142e48','#48617b','#006c63','#ad421c'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,
    'axes.spines.left':False,'axes.spines.right':False,'axes.edgecolor':'#d8e1ea',
    'text.color':navy,'axes.labelcolor':muted,'xtick.color':muted,'ytick.color':muted,'font.size':10})
fig=plt.figure(figsize=(8.5,11))
def label(x,y,s,size=11,c=navy,weight='normal',**kw):
    fig.text(x,y,s,size=size,color=c,weight=weight,linespacing=1.42,va='top',**kw)
def axis(rect):
    a=fig.add_axes(rect)
    a.axvspan(1.25,6,color='#e8f4f3')
    a.grid(axis='y',lw=.7,color='#cdd9e1')
    a.tick_params(length=0,pad=6)
    a.set_xlim(0,6)
    a.set_xticks([0,1.25,2,3,4,5,6],['0','1.25','2','3','4','5','6'])
    return a

label(.08,.945,'HDblast   /   CLOUD 6      •      LOCAL FOLLOW-UP',10,teal,'bold')
label(.92,.945,'12 DEC 2026',10,muted,'bold',ha='right')
label(.08,.896,'What happens when the drive stops?',21,navy,'bold')
label(.08,.842,'We stopped the external drive while the electric field was still positive.\nThe charged particles kept moving. Their current reversed the field later,\nwith no further work from outside.',11.6)
label(.08,.74,'Electric field relative to the reference peak',12,navy,'bold')
a=axis([.16,.5,.745,.204])
r=d['1.25-0.0-main']
x,e,m=np.array(r['trace']).T
a.axhline(0,color=muted,lw=1)
a.plot(x,e,c=teal,lw=2.6)
y,v,w=np.array(old['trace']).T
a.plot(y,v,'--',c=rust,lw=1.8)
a.set_ylim(-.3,1.05)
a.set_yticks([-.25,0,.25,.5,.75,1])
a.scatter([r['zeroes'][0]],[0],c=teal,s=32,zorder=4)
a.text(2,.78,'No external work after 1.25',color=teal,weight='bold')
a.text(3.47,.1,'Reversal at 3.38',color=teal,weight='bold')
a.text(3.15,-.24,'Earlier run with continued drive',color=rust,fontsize=9.5)
label(.08,.433,'Where the energy goes after the drive stops',12,navy,'bold')
a=axis([.16,.225,.745,.175])
total=r['off']['total']
sel=x>=1.25
a.plot(x[sel],m[sel]/total,c=navy,lw=2.4)
a.plot(x[sel],.5*e[sel]**2/total,c=teal,lw=2.4)
a.set_yticks([0,.25,.5,.75,1],['0','25%','50%','75%','100%'])
a.set_ylim(-.03,1.05)
a.set_xlabel('Time from pulse center in units of the pulse width',labelpad=9)
a.text(2.1,.7,'Charged modes',color=navy,weight='bold')
a.text(2.1,.18,'Electric field',color=teal,weight='bold')
label(.08,.135,'At reversal, the electric field briefly holds no energy. By time 6 it has recovered\n27% of the combined energy. This limited calculation has no gravity or collisions.\nIt tests an electric field in a finite set of modes. The fate of the shell remains open.',10.4,muted)
fig.savefig(root/'release.pdf')
