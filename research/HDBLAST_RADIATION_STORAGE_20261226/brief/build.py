"""Draw the four-page report from the source-label simulation. Matplotlib 3.10.8."""
import csv
from math import exp
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter

base = Path(__file__).resolve().parent.parent
with (base/'sim/observations.csv').open() as f:
    rows = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
data = {(r['time'],r['mode'],r['shift']):r for r in rows}
def percent(t,k,x=0,field='flux'):
    return 100*(data[t,k,x][field]/data[t,0,x][field]-1)

ink,grey,teal,orange,rule,mist = '#123448','#405966','#00665E','#A53E19','#CADBD8','#EBF5F3'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey})
site='https://maldonado-research.github.io/HDblast/arrival/#storage'
repo='https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_RADIATION_STORAGE_20261226'
def put(x,y,s,size=11,c=ink,bold=False,**kwargs):
    fig.text(x,y,s,fontsize=size,weight='bold' if bold else 'normal',color=c,
             va='top',linespacing=1.45,**kwargs)
def page(n,tag,title):
    global fig
    fig=plt.figure(figsize=(8.27,10.8))
    put(.09,.948,'HDBLAST     /     '+tag,10,teal,True)
    put(.91,.948,'26 DECEMBER 2026',10,grey,True,ha='right')
    put(.088,.898,title,21,ink,True)
    put(.09,.056,'Ricardo Maldonado',9,grey,True)
    put(.41,.056,'Interactive comparison',9,teal,url=site)
    put(.69,.056,'Code and data',9,teal,url=repo)
    put(.91,.056,f'{n} / 4',9,grey,True,ha='right')
def axes(bounds):
    ax=fig.add_axes(bounds)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis='y',lw=.7,color=rule)
    ax.tick_params(length=0,pad=7,labelsize=10)
    return ax
def finish():
    fig.canvas.draw()
    for item in fig.texts:
        bb=item.get_window_extent(fig.canvas.get_renderer())
        assert bb.x0>.03*fig.bbox.width and bb.x1<.97*fig.bbox.width, item.get_text()
    pdf.savefig(fig)
    plt.close(fig)

with PdfPages(base/'storage.pdf',metadata={'Title':'How long can the emitter hold light?',
              'Author':'Ricardo Maldonado','CreationDate':None,'ModDate':None}) as pdf:
    page(1,'RADIATION IN STORAGE','How long can the emitter hold light?')
    put(.09,.836,'The radiation inside a gravitating source contributes to its pressure. That limits\n'
                  'how much light the source can hold while it changes the direction of a beam.\n'
                  'An expanding receiver can still see a brighter late pulse at fixed emitted power.',11.4)
    put(.09,.726,'Late mean flux compared with an unsteered beam',13,ink,True)
    t=.00016
    ax=axes([.255,.462,.615,.223])
    vals=[percent(t,k) for k in (2,3,4,5)]
    ax.set(xlim=(-3.85,1.2),ylim=(-.6,3.6),xticks=(-3,-2,-1,0,1),
           yticks=(3,2,1,0),yticklabels=('Wider A','Wider B','Short A','Short B'))
    ax.grid(False,axis='y')
    ax.grid(True,axis='x',color=rule,lw=.7)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}%'))
    ax.axvline(0,color=grey,lw=1)
    for i,val in enumerate(vals):
        color=teal if i%2==0 else orange
        ax.barh(3-i,val,.41,color=color,zorder=3)
        label_x = val+.08 if val>0 or i==1 else val-.08
        ax.text(label_x,3-i,f'{val:+.3f}%'.replace('-','−'),
                ha='left' if label_x>val else 'right',va='center',fontsize=10,
                color='white' if i==1 else color,weight='bold')
    put(.09,.397,'The two frequency groups have mean residence times of 0.00016 and 0.00032.\n'
                  'Each emits half of the total power at every age. Each A and B pair has the same\n'
                  'steering power spectrum. Their directions change at different times.',10.4,grey)
    put(.09,.29,'Why the increase matters',13,teal,True)
    put(.09,.247,'Wider A raises late flux by 0.557% even though the receiver collects 0.024% less\n'
                  'energy by closing. A single exposure can give a misleading energy comparison.\n'
                  'All four histories deliver less cumulative energy than their matched control.',11)
    put(.09,.143,'This is a five-dimensional model calculation. The source, pulse and absorbing\n'
                  'surface are assumed. No cosmological observation enters the comparison.',10.2,grey)
    finish()

    page(2,'PASSIVE RELEASE','Why the old direction stays bright')
    put(.09,.836,'Let F be the outgoing power in a fixed set of directions. With an exponential\n'
                  'residence time T, the energy still waiting is TF. A nonnegative input P gives',11.3)
    put(.125,.755,r'$T\,dF/ds=P-F\qquad\Longrightarrow\qquad F(s)\geq F(0)\,e^{-s/T}.$',16,teal)
    put(.09,.677,'Remaining output after feed stops',13,ink,True)
    ax=axes([.158,.416,.705,.225])
    xs=[j/100 for j in range(601)]
    ax.set(xlim=(0,6),ylim=(0,1.05),xticks=range(7),yticks=[0,.25,.5,.75,1])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{100*x:g}%'))
    for scale,c,style in [(1,teal,'-'),(2,orange,'--')]:
        ax.plot(xs,[exp(-x/scale) for x in xs],color=c,ls=style,lw=2.2)
    ax.text(1.86,.53,'Longer residence',color=orange,weight='bold')
    ax.text(.38,.145,'Shorter',color=teal,weight='bold')
    put(.287,.369,'Elapsed time in units of the shorter lifetime',10,grey)
    put(.09,.303,'A moving edge leaves a fading tail',13,teal,True)
    put(.09,.26,'The old beam required an angle to lose all power as its edge passed. This is\n'
                  'impossible for fixed directions with positive exponential lifetimes and no other\n'
                  'exit. Even the fastest branch has a positive tail at every finite time.',11)
    put(.09,.159,'For wider B at age 0.6425 with minimum lifetime 0.00016, enforcing the old profile\n'
                  'would require removing more than 431 parts per million of the emitted power at\n'
                  'that instant. The new model lets earlier directions keep radiating instead.',10.2,grey)
    finish()

    page(3,'THE SOURCE CONSTRAINT','Pressure limits storage during launch')
    put(.09,.831,'A stationary emitter of radius 1.8 feeds the moving shell through an anti-de Sitter\n'
                  'region on each side. The thermal material, internal work store and waiting radiation\n'
                  'have pressures equal to their energy density times +1, −1 and +⅓ respectively.',10.9)
    put(.09,.717,'Balance per unit proper area of each emitter',13,teal,True)
    put(.10,.656,r'$B=\frac{3}{2}\tau J,\qquad V=V_*-\frac{B}{3},\qquad V\geq R_c.$',17,ink)
    put(.09,.577,'Here J is the output power per area, τ the shorter mean residence time, and B the\n'
                  'stored radiation energy. Gravity fixes the pressure deficit 2V*. The remaining store V\n'
                  'must cover the steering reserve of 0.000005. The second lifetime is always 2τ.',10.5,grey)
    put(.09,.47,'Conditional bounds on the shorter residence time',13,ink,True)
    for j,(val,description,c) in enumerate([
           ('≤ 0.000162','Passes the stated local tests through age 0.8',teal),
           ('≈ 0.000162208','Local numerical estimate near the end of launch',grey),
           ('≥ 0.0001624','Fails by emitter age 0.10',orange)]):
        y=.411-j*.059
        put(.091,y,val,12,c,True)
        put(.365,y,description,10.6,ink)
    put(.09,.221,'The proven bounds leave a narrow gap. All times are in units of the anti-de Sitter\n'
                  'radius with light speed one. Steering begins at age 0.52, well after this constraint.',10.4,grey)
    put(.09,.137,'The frequency groups alternate in fixed bands. Each has more than 47.4% of the\n'
                  'continuum capacity per angle and needs less than 44.01%. The supply test assumes\n'
                  'selectable thermal modes, continuous normal frequencies and lossless routing.',10.1,grey)
    finish()

    page(4,'SENSITIVITY AND LIMITS','Move the start of the exposure')
    put(.09,.832,'Each observation lasts one unit on the wall clock. Positive shifts start later.\n'
                  'Compare the same power histories with the unsteered beam in each window.',11.2)
    put(.09,.744,'Shorter pair near the original start',13,ink,True)
    ax=axes([.154,.489,.714,.2])
    xs=[j/100 for j in range(-5,6)]
    for k,c,ls in [(4,teal,'-'),(5,orange,'--')]:
        ax.plot(xs,[percent(t,k,x) for x in xs],ls=ls,lw=1.8,color=c,marker='o',ms=4)
    ax.set(xlim=(-.05,.05),ylim=(-.9,.7),xticks=[-.05,-.03,-.01,0,.01,.03,.05],
           yticks=[-.8,-.4,0,.4])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}%'))
    ax.axhline(0,color=grey,lw=.9)
    ax.axvline(0,color=grey,ls=':',lw=.9)
    ax.text(.034,.54,'A',weight='bold',color=teal)
    ax.text(.04,.08,'B',weight='bold',color=orange)
    put(.09,.424,'With τ = 0.00016 the two changes have opposite signs at zero. Shift by −0.01 and\n'
                  'both histories dim. Shift by +0.01 and both brighten. Over 126 sampled starts,\n'
                  'the wider pair disagrees at 76 and the shorter pair at one. Windows overlap.',10.6,grey)
    put(.09,.315,'Which changes can the source support?',13,teal,True)
    put(.09,.271,'Short B brightens by 0.0018% at τ = 0.00028 and dims by 0.0042% at 0.00032.\n'
                  'Both settings fail the pressure test. They illustrate how a propagation calculation\n'
                  'alone can admit an inconsistent source. The scan gives no universal threshold.',10.8)
    put(.09,.168,'Two numerical solvers agree on all 1,008 sampled signs with storage in the admitted\n'
                  'runs. A wave model must still pay for changing the transmission, track returning\n'
                  'radiation and test whether the receiving material can thermalize.',10.3,grey)
    finish()
