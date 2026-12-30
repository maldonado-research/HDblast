"""Recreate the illustrated note with Python 3.12 and Matplotlib 3.10.8."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

root=Path(__file__).resolve().parent
ink,gray,green,rust,rule,mint='#103348','#47616E','#00655C','#AA3D13','#C8DAD9','#E7F4F1'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray})
site='https://maldonado-research.github.io/HDblast/arrival/#streams'
repo='https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_STREAMS_20261230/'

def read(name):
    with (root/name).open() as f:
        return list(csv.DictReader(f))

def put(x,y,s,size=10.4,c=ink,bold=False,**kw):
    fig.text(x,y,s,va='top',color=c,weight='bold' if bold else 'normal',
             linespacing=1.4,fontsize=size,**kw)

def line(y):
    fig.add_artist(Line2D([.085,.915],[y,y],lw=.9,color=rule,transform=fig.transFigure))

def page(num,label,title,summary,path):
    global fig
    fig=plt.figure(figsize=(8.27,10.8))
    put(.085,.947,'HDBLAST    /    '+label,9.5,green,True)
    put(.915,.947,'30 DECEMBER 2026     /     '+str(num)+' OF 3',9.5,gray,True,ha='right')
    line(.913)
    put(.082,.89,title,18.6,ink,True)
    put(.085,.835,summary,10)
    line(.067)
    put(.085,.051,'Ricardo Maldonado    /    AI-assisted theoretical and numerical study',8.3,gray)
    put(.774,.051,'Derivation',8.3,green,True,ha='right',url=repo+path)
    put(.915,.051,'Interactive',8.3,green,True,ha='right',url=site)

def axes():
    ax=fig.add_axes([.174,.474,.719,.204])
    ax.spines[:].set_visible(False)
    ax.grid(axis='y',color=rule,lw=.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=6,labelsize=9)
    return ax

def band(y,label):
    fig.add_artist(Rectangle((.085,y-.046),.83,.064,transform=fig.transFigure,color=mint))
    put(.50,y,label,10,green,True,ha='center')

def save():
    pdf.savefig(fig)
    plt.close(fig)

def col(rows, key):
    return [float(r[key]) for r in rows]


def short(text):
    put(.085,.117,text,9.2,rust,True)


def compare(rows, title, color, style):
    x, y = col(rows, 'u'), col(rows, 'y')
    ax.plot(x,y,style,lw=1.85,color=color,label=title)
    ax.plot(x[-1],y[-1],'o',ms=5,color=color)


waves = read('waves.csv')
dust = read('dust.csv')
ref = next(r for r in waves if r['run']=='fine_disabled')
gas = [r for r in dust if r['steps']=='8256']
fit = next(r for r in gas if .55 < float(r['f']) < .56)
f = float(fit['f'])
target = [r for r in read('signals.csv') if r['run']==ref['run']]
fitted = [r for r in read('paths.csv') if float(r['f'])==f]
assert abs(float(ref['R'])-float(fit['R'])) < 1.e-8 and round(f,8)==.55036688
for path, model, key in ((target,ref,'flux'),(fitted,fit,'energy')):
    assert abs(float(path[-1][key])-float(model['energy'])) < 1.e-12
    assert float(path[-1]['u'])==.516 and path[-1]['y']==model['y']
energy_ratio = float(fit['energy'])/float(ref['energy'])
assert round(energy_ratio,2)==4.11 and float(fit['y'])<0<float(ref['y'])
title='Can particles deliver the same pulse?'
with PdfPages(root/'report.pdf',metadata={'Title':title, 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'A MOVING SOURCE',title,
         'Two expanding-shell simulations start from the same empty gap in five dimensions.\n'
         'One carries a scalar wave. The other carries radial massless particles. Each evolves\n'
         'under its own gravity. Can adjusting reflection make the outcomes agree?', 'evolution.md')
    put(.085,.751,'Nearly equal receiver radii, opposite emitter velocities',12,green,True)
    put(.085,.719,'Emitter velocity during the later pulse    /    positive values indicate outward motion',9.3,gray)
    ax=axes()
    ax.axhline(0,color=gray,lw=.85)
    compare(target,'Wave',green,'-')
    compare(fitted,'Particles',rust,'--')
    ax.legend(loc='lower left',frameon=False,fontsize=9)
    ax.set(xlim=(.20,.524),ylim=(-.03,.025),xticks=[.20,.25,.30,.35,.40,.45,.50])
    ax.set_ylabel('Emitter velocity',labelpad=7,size=9.5)
    ax.set_xlabel('Emitter proper time in AdS units',labelpad=7,size=9.5)
    put(.085,.403,'One fitted number',12,green,True)
    put(.085,.369,'We fitted the reflected fraction of incident particle power to '+f'{f:.8f}'+' on 2,064 steps.\n'
        'Keeping that setting on 8,256 steps gave radius 5.266604 at age 0.516, matching the\n'
        'wave to six decimals. Emitter velocities were −0.01433 for particles and +0.00516 for the wave.',9.8)
    band(.267,f'Net energy deposited     /     Particles  {float(fit["energy"]):.5f}        Wave  {float(ref["energy"]):.5f}        Ratio  {energy_ratio:.2f}×')
    put(.085,.198,'Both use the wave’s net power, charge and pressure-to-density schedules at the emitter.\n'
        'The particle receiver stores radiation. The wave excites a surface field with its direct drive\n'
        'off. Energy counts both faces per unit solid angle before expansion work.',9.8)
    short('The radius was a fitting target. Changing the receiver also affects the comparison.')
    save()

    ratios=col(waves,'ratio')
    assert len(ratios)==9 and max(ratios)<1 and min(ratios)>.9723
    assert all(abs(float(r['Y'])/float(r['X'])-float(r['ratio']))<1.e-11 for r in waves)
    page(2,'TWO CLOCKS','A test over the full pulse',
         'Use two radial light signals to mark the start and end of the same interval on both\n'
         'shells. Each shell measures time on its own clock. For freely traveling radial massless\n'
         'particles in an initially empty gap, the receiver integral must equal or exceed the source’s.',
         'integral.md')
    put(.085,.751,'All nine wave histories fall below the radial limit',12,green,True)
    put(.085,.719,'Finest runs shown    /    1,280 radial cells for waves    /    8,256 time steps for particles',9.3,gray)
    ax=axes()
    ax.set_position([.302,.476,.593,.206])
    rows = [r for r in waves if r['cells']=='1280']+gas
    assert [r['run'] for r in rows[:3]]==['fine_disabled','fine_centered','fine_offset']
    assert col(gas,'f')==[0.,.5,f,1.]
    names=['Wave · drive off','Wave · centered','Wave · offset',
           'Particles · 0%','Particles · 50%','Particles · fitted','Particles · 100%']
    values=col(rows,'ratio')
    ax.grid(axis='y',visible=False)
    ax.grid(axis='x',color=rule,lw=.7)
    ax.axvline(1,color=ink,lw=1.1)
    for i,r in enumerate(values):
        c = rust if i<3 else green
        ax.hlines(i,min(1,r),max(1,r),lw=2,color=c)
        ax.plot(r,i,'o' if i<3 else 's',color=c,ms=5)
        ax.text(r+(-.001 if i<3 else .001),i,f'{r:.5f}',color=c,va='center',
                ha='right' if i<3 else 'left',fontsize=8.5)
    ax.set(yticks=range(7),yticklabels=names,ylim=(6.6,-.6),xlim=(.962,1.018),
           xticks=[.97,.98,.99,1,1.01])
    ax.set_xlabel('Receiver / source integral     Y / X',labelpad=7,size=9.5)
    put(.085,.403,'What the clocks measure',12,green,True)
    put(.085,.369,'Integrate the square root of net power L over emitter time u. At the receiver,\n'
        'combine normal pressure P and net flux j on one face. Multiply their sum by half the\n'
        'cubed receiver radius to get W. Integrate its square root over receiver time τ.',9.8)
    band(.267,'X = ∫ √L du           Y = ∫ √W dτ           Radial particles require Y / X ≥ 1')
    put(.085,.198,'Returning particles can lower the net source power. The receiver combination isolates\n'
        'the outward stream. Across three grids and three wave drives, the ratio ranges from\n'
        f'{min(ratios):.5f} to {max(ratios):.5f}. The absorbing particle control agrees with unity to within 10⁻⁸ here.',9.8)
    short('This test uses local stresses and timing. The receiver radius alone cannot decide it.')
    save()

    page(3,'THE FIRST ARRIVAL','Could oblique or massive particles work?',
         'Slower particles and angled paths delay the pulse. The emitter’s normal pressure limits\n'
         'how much delay these trajectories can supply. A separate calculation tests an interval\n'
         'that shrinks to the instant of launch from the initially empty gap.', 'broad.md')
    put(.085,.751,'How fast does the received signal fall behind?',12,green,True)
    put(.085,.719,'Wave with direct drive off    /    numerical estimates are sensitive to the first time steps',9.3,gray)
    initial=read('opening.csv')
    ax=axes()
    e,R,m=1.8,2.,8.
    b=(1+e**2-m/e**2)**.5
    lam=63.
    def F(r):
        return 15*r/4-(lam+.75)/r-3*m/(4*r**3)
    delta=3*b/(4*e)+(F(R)-F(e))/(2*b)
    limit=4*(R-e)/b*(lam-9*b*b/4)/(8*e*e)
    assert round(delta,6)==2.271744 and round(limit,6)==1.368765
    for grid,n,c,marker in [('pilot',320,rust,'o'),('mesh',640,gray,'s'),('fine',1280,green,'-')]:
        opening=[r for r in initial if r['grid']==grid and float(r['u'])<=.002]
        t=col(opening,'u')
        val=[(1-float(r['A'])/float(r['L']))/float(r['u']) for r in opening]
        ax.plot([1000*q for q in t],val,marker,color=c,lw=1.8,ms=4,mfc='white',label=f'{n:,} cells')
    ax.axhline(delta,color=ink,ls='--',lw=1,label='Analytic limit')
    ax.set(xlim=(0,2.03),ylim=(2.21,2.53),xticks=[0,.5,1,1.5,2.])
    ax.legend(loc='upper right',ncol=2,frameon=False,fontsize=8.8)
    ax.set_ylabel('Estimated opening slope',labelpad=6,size=9.5)
    ax.set_xlabel('Emitter time in thousandths of an AdS time unit',labelpad=7,size=9.5)
    put(.085,.403,'A limit on the opening slope',12,green,True)
    put(.085,.369,'With clock rate C = dτ/du, the chart shows (1 − C²W/L) divided by emitter time u.\n'
        'A weighted integral over the opening interval bounds the limiting coefficient if particles\n'
        'also match the source flux and pressure, clocks, radii and the receiver’s full bulk stress.',9.8)
    band(.267,f'Wave limit   {delta:.6f}         /         Collisionless particle ceiling   {limit:.6f}')
    put(.085,.198,'The bound allows masses and arbitrary directions in a regular gap with geodesic travel.\n'
        'It applies in the short-time limit. The chart shows the numerical wave at finite times.\n'
        'Interactions, interior production or an earlier particle population require another test.',9.8)
    short('These are predictions within a gravitational model. No cosmological detection follows.')
    save()
