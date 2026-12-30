"""Recreate the illustrated note with Python 3.12 and Matplotlib 3.10.8."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import transport

root=Path(__file__).resolve().parent
ink,gray,green,rust,rule,mint='#103348','#47616E','#00655C','#AA3D13','#C8DAD9','#E7F4F1'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray})
site='https://maldonado-research.github.io/HDblast/arrival/#mixture'
repo='https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_MIXTURE_20261230/'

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

with PdfPages(root/'report.pdf',metadata={'Title':'Can a fluid and particles imitate the wave?',
              'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'THE COMPETING SOURCE','Can a fluid and particles imitate the wave?',
         'Consider an expanding shell that receives a scalar pulse in five dimensions. A stiff fluid\n'
         'and massless particles reproduce the wave’s full stress at 5,732 individual events. Can\n'
         'one such mixture follow the pulse through the region next to the shell?', 'transport.md')
    put(.085,.751,'The fluid leaves the range allowed by the particles',12,green,True)
    put(.085,.719,'640 radial cells   /   centered drive   /   largest allowed initial rapidity',9.3,gray)
    data=transport.groups(root/'jets.csv')['mesh_centered']
    path=transport.path(data)
    shown=[row for row in data if row[1]<4.105]
    R=[r[1] for r in shown]
    ax=axes()
    ax.fill_between(R,[r[5] for r in shown],[r[6] for r in shown],color=mint)
    ax.plot(R,[r[5] for r in shown],color=green,lw=1.2)
    ax.plot(R,[r[6] for r in shown],color=green,lw=1.2)
    ax.plot(R[:len(path)],path,color=rust,lw=2)
    ax.plot(R[len(path)-1],path[-1],'o',ms=5,color=rust)
    ax.text(4.058,.058,'Allowed range',color=green,size=9.2,weight='bold')
    ax.text(4.012,.17,'Fluid motion',color=rust,size=9.2)
    ax.annotate('First failure',xy=(R[len(path)-1],path[-1]),xytext=(4.061,-.112),color=rust,
                size=9.2,arrowprops={'arrowstyle':'->','color':rust})
    ax.set(xlim=(4,4.10),ylim=(-.26,.26),xticks=[4.,4.02,4.04,4.06,4.08,4.10])
    ax.set_ylabel('Fluid rapidity',labelpad=8,size=9.5)
    ax.set_xlabel('Shell radius in AdS units',labelpad=7,size=9.5)
    put(.085,.403,'How the test works',12.1,green,True)
    put(.085,.369,'Rapidity measures motion relative to the shell. For a stiff fluid, pressure equals rest\n'
        'energy density. Massless particles contribute zero stress trace, so the wave fixes the\n'
        'fluid density. Its steep outward rise pushes the fluid inward.',10)
    band(.268,'Maximum duration under the tested bounds   <   0.050      /      Sampled span   >   0.35')
    put(.085,.198,'If the bounds found in these simulations hold throughout the interval and each\n'
        'sector conserves energy and momentum separately, no starting speed can sustain the\n'
        'fit. The plotted trajectory first fails after about 0.026 in wall proper time.',10)
    put(.085,.119,'This tests a bulk stress history. A model matching only shell motion remains possible.',9.3,rust,True)
    save()

    page(2,'THE FIRST ARRIVAL','An empty receiver changes the test',
         'The receiver starts with zero scalar field and field velocity. During any nontrivial regular\n'
         'launch in this model, the pressure along the shell on the bulk side must turn negative.\n'
         'Free particles, even massive ones, and a positive stiff fluid cannot supply that sign.', 'exchange.md')
    put(.085,.751,'Pressure along the shell during the first pulse',12,green,True)
    put(.085,.719,'Direct drive disabled   /   all three drive settings share this early history',9.3,gray)
    ax=axes()
    ax.axhspan(-1,0,color='#FAEDE6')
    ax.axhline(0,color=gray,lw=.8)
    table=read('launch_curve.csv')
    for grid,step in [('mesh',1),('pilot',25)]:
        rows=[r for r in table if r['grid']==grid][::step]
        ax.plot([float(r['R']) for r in rows],[1000*float(r['t']) for r in rows],
                '-' if grid=='mesh' else 'o',lw=2,ms=4,color=green if grid=='mesh' else rust,
                markerfacecolor='white',label='640 cells' if grid=='mesh' else '320 cells')
    ax.legend(loc='upper left',ncol=2,frameon=False,fontsize=9)
    ax.set_ylabel('Pressure in thousandths',labelpad=8,size=9.5)
    ax.set_xlabel('Shell radius in AdS units',labelpad=7,size=9.5)
    ax.set(xlim=(2,2.255),ylim=(-1,1.55),xticks=[2,2.05,2.10,2.15,2.20,2.25])
    ax.text(2.075,-.154,'Negative pressure',color=rust,va='top',size=9)
    put(.085,.403,'Why it has to happen',12.1,green,True)
    put(.085,.368,'If the pressure stayed nonnegative, the normal field gradient could never exceed\n'
        'the field speed in magnitude. The wall equation would then bound the rate of growth\n'
        'of the squared field and speed by a constant times their sum.',10)
    band(.266,'Starting from zero, that bound would keep the field at zero throughout the launch.')
    put(.085,.197,'All three resolutions put the sampled minimum near radius 2.10. At 1,280 cells the\n'
        'pressure there is about −35% of the bulk energy density. The pressure comes from\n'
        'the wave. It excludes the shell’s own tension and the cosmological constant.',10)
    put(.085,.119,'Other initial states, different boundary forces or additional stresses may evade this test.',9.2,rust,True)
    save()

    page(3,'RELIABILITY','Three resolutions and a local cross-check',
         'The pressure gradient can be reconstructed from field values inside the gap or from\n'
         'the wave equation at the receiver. The estimates differ most near radius 4.2. The\n'
         'largest disagreement shrinks as the spatial and time steps decrease together.', 'compatibility.md')
    put(.085,.743,'Comparing the two derivative estimates',12,green,True)
    for i,(x,label) in enumerate(zip([.085,.34,.578,.904],['Radial cells','Events','Max. difference','Earliest failure¹'])):
        put(x,.697,label,9.3,gray,True,ha='left' if i==0 else 'right')
    line(.67)
    tests=read('transport.csv')+read('fine.csv')
    rad=read('radial.csv')+read('fine.csv')
    for i,(grid,label) in enumerate([('pilot','320'),('mesh','640'),('fine','1,280')]):
        rows=[r for r in tests if r['run'].startswith(grid)]
        err=max(float(r['max_relative']) for r in rad if r['run'].startswith(grid))
        t=min(float(r['first_below_time']) for r in rows)
        for j,(x,s) in enumerate(zip([.085,.34,.578,.904],[label,f"{sum(int(r['count']) for r in rows):,}",f'{err:.2%}',f'{t:.5f}'])):
            put(x,.656-i*.044,s,10.4,green if j==2 else ink,j==2,ha='left' if j==0 else 'right')
    line(.529)
    put(.085,.512,'¹ Time from first sampled launch radius near 4 to first sampled failure, shortest of three drives.\n'
        'Differences use the absolute error of the six-point estimate relative to the wall formula.\n'
        'These related simulations do not provide a statistical confidence interval.',8.7,gray)
    put(.085,.421,'A second way to rule out a fit',12,green,True)
    put(.085,.385,'A smooth radial fluid must give the same result when differentiated first in time and\n'
        'then in space, or in the opposite order. Conservation turns this into a quadratic test\n'
        'for the velocity. A match needs a root in the range allowed by the remaining stress.',10)
    band(.282,'No allowed root at any sampled event    /    Four simple scalar controls pass')
    put(.085,.217,'The tests use numerical fields and derivatives. Exact arithmetic on recorded values\n'
        'cannot remove simulation error. Energy exchange, additional matter, a different trace\n'
        'or a different geometry could change the conclusion.',10)
    put(.085,.13,'Next test',10,green,True)
    put(.227,.13,'Match the shell data alone and let the alternative evolve under its own gravity.\n'
        'Compare the resulting light paths, forces and energy budget.',9.2)
    save()
