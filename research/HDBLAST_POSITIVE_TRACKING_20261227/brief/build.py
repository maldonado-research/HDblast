"""Render the four-page angular tracking report with Matplotlib 3.10.8."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter

base = Path(__file__).resolve().parent.parent

ink,grey,teal,orange,rule,mist = '#123448','#405966','#00665E','#A53E19','#CADBD8','#EBF5F3'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey})
site='https://maldonado-research.github.io/HDblast/arrival/#tracking'
repo='https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_POSITIVE_TRACKING_20261227'
def put(x,y,s,size=11,c=ink,bold=False,**kwargs):
    fig.text(x,y,s,fontsize=size,weight='bold' if bold else 'normal',color=c,
             va='top',linespacing=1.45,**kwargs)
def page(n,tag,title):
    global fig
    fig=plt.figure(figsize=(8.27,10.8))
    put(.09,.948,'HDBLAST     /     '+tag,10,teal,True)
    put(.91,.948,'27 DECEMBER 2026',10,grey,True,ha='right')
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

with (base/'numerical/history.csv').open() as f:
    rows=[r for r in csv.DictReader(f) if r['mode']=='B']
with (base/'numerical/means.csv').open() as f:
    table=sorted([r for r in csv.DictReader(f) if r['rate']=='48000'],
                 key=lambda r:(r['tau'],r['mode']))
assert len(rows)==281 and len(table)==4
with PdfPages(base/'tracking.pdf',metadata={'Title':'How closely can stored radiation follow a moving beam?',
            'Author':'Ricardo Maldonado','CreationDate':None,'ModDate':None}) as pdf:
    page(1,'ANGULAR TRACKING','Can stored light follow a moving beam?')
    put(.09,.833,'The source releases light in directions chosen earlier. Can a correction at the\n'
                  'inlet compensate for that delay without drawing extra power?',11.3)
    put(.09,.738,'Less than one fifth of the original error',18,teal,True)
    put(.09,.687,'The correction reduces the mean angular error by more than a factor of five\n'
                  'in four model cases. A residual error is unavoidable. The improvement survives\n'
                  'a short smoothing of the inputs when the target has the same delay.',10.7)
    put(.09,.565,'Beam B  /  Shorter storage time 0.00016',11,ink,True)
    ax=axes([.152,.316,.746,.217])
    for key,c,style in [('original_16',orange,'-'),('corrected_16',teal,'-')]:
        ax.plot([float(r['age']) for r in rows],[float(r[key])/1e4 for r in rows],
                lw=2.1,c=c,ls=style)
    ax.set(xticks=[.52,.56,.6,.64,.68,.72,.76,.8],xlim=(.52,.8),ylim=(-.03,1.04),
           yticks=[0,.25,.5,.75,1])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:g}%'))
    ax.text(.531,.82,'Original input',color=orange,weight='bold')
    ax.text(.531,.20,'Corrected input',color=teal,weight='bold')
    put(.517,.265,'Emitter age in model units',9.3,grey,ha='center')
    put(.09,.214,'The curves show numerical estimates of instantaneous error at the emitter.\n'
                  'The fivefold guarantee applies to a power-weighted average over the interval.\n'
                  'It follows from inequalities independent of this angular simulation.',10.2)
    put(.09,.125,'All times use the anti-de Sitter radius with light speed one. No detection is claimed.',9.8,grey)
    finish()
    page(2,'THE GUARANTEE','What the bounds rule out')
    put(.09,.836,'At each age, compare the fraction of power inside any set of directions with the\n'
                  'target fraction. The largest absolute difference is the total variation distance.\n'
                  'Average it over ages 0.52 to 0.80, giving brighter times greater weight.',10.7)
    put(.09,.715,'Mean angular error in parts per million',12,teal,True)
    for x,t in zip([.09,.24,.44,.625,.91],['Beam','Lifetime','Any feed ≥','Corrected ≤','Original >']):
        put(x,.658,t,9.5,grey,True,ha='right' if x==.91 else 'left')
    for i,(r,lo,hi,old) in enumerate(zip(table,[5.23,10.24,18.26,33.35],
                                           [29.22,53.32,89.42,154.04],[486,486,778,778])):
        for j,(x,v) in enumerate(zip([.09,.24,.44,.625,.91],
               [r['mode'],f"{float(r['tau']):.5f}",f'{lo:.2f}',f'{hi:.2f}',str(old)])):
            put(x,.606-.047*i,v,11,[ink,ink,ink,teal,orange][j],True,ha='right' if j==4 else 'left')
    put(.09,.393,'The table uses the original target and power history. The lifetime is the shorter\n'
                  'of two mean waiting times in ratio one to two. The “any feed” column allows a\n'
                  'different split of directions between branches while preserving total output.',10.2,grey)
    put(.09,.280,'Why there must be some error',12,teal,True)
    put(.09,.231,'Positive exponential release leaves some radiation in old directions after the\n'
                  'target has moved on. Following a moving angular cut gives a lower bound on\n'
                  'this error. For B at 0.00016 even the best admissible input must miss by at least\n'
                  '33.35 ppm. The correction achieves at most 154.04 ppm. The optimum is open.',10.6)
    finish()
    page(3,'SOURCE PHYSICS','Paying for the correction')
    put(.09,.833,'Each branch first tries to compensate for its delay T. In full-power units the\n'
                  'signed input for a desired outgoing distribution F would be',10.8)
    put(.09,.743,r'$g_T = F + T\,\partial_s F$',18,teal)
    put(.09,.669,'A receding beam edge can make this negative. Set the negative region to zero\n'
                  'and reduce the remaining positive input by a common factor to preserve the\n'
                  'total. This costs the least possible absolute change at that instant. It need not\n'
                  'minimize the error accumulated over an entire pulse.',10.6)
    put(.09,.532,'Thermal supply',12,teal,True)
    put(.09,.485,'The corrected input requires less than 44.1% of full thermal power at every\n'
                  'angle in each branch. The two disjoint frequency classes each supply more\n'
                  'than 47.45% under ideal routing.',10.6)
    put(.09,.374,'Pressure limits the waiting time',12,teal,True)
    put(.09,.326,'The source has to support the stored light as well as the steering mechanism.\n'
                  'With the chosen surface stresses and reserve, the maximum shorter lifetime\n'
                  'for the corrected input lies between',10.6)
    put(.09,.222,'0.000162313989   and   0.000162313991',15,teal,True)
    put(.09,.159,'This tight mathematical interval applies before smoothing. The limiting event\n'
                  'occurs just before full power at age 0.10. The assumed material properties\n'
                  'have no comparable physical precision.',10.1,grey)
    finish()
    page(4,'WAVE TEST','A problem at the first instant')
    put(.09,.837,'For an empty store and positive residence time, the model asks for output\n'
                  'power rising as age squared. Input power must then rise linearly. Its square\n'
                  'root starts too abruptly to have a finite second frequency moment.',10.8)
    ax=axes([.15,.524,.74,.19])
    import numpy as np
    x=np.linspace(0,1.6,321)
    h=np.minimum(x,1)
    # Convolution of a linear ramp with the normalized sine-squared kernel.
    value=x*h-.5*h*h-(x-h)*np.sin(2*np.pi*h)/(2*np.pi)-(1-np.cos(2*np.pi*h))/(4*np.pi**2)
    ax.plot(x,np.sqrt(x),lw=2,c=orange)
    ax.plot(x,np.sqrt(np.maximum(value,0)),lw=2,c=teal)
    ax.set(xlim=(0,1.6),ylim=(0,1.35),xticks=[0,.4,.8,1.2,1.6],yticks=[0,.5,1])
    ax.text(.18,1.01,'Sharp start',weight='bold',color=orange)
    ax.text(.91,.19,'Smoothed',weight='bold',color=teal)
    put(.52,.475,'Age divided by the smoothing duration',9.5,grey,ha='center')
    put(.09,.426,'Illustration using the square root of a linear input and of its causal average.\n'
                  'Amplitudes share a normalization. The calculation averages power.',9.8,grey)
    put(.09,.329,'A finite envelope is only the first test',12,teal,True)
    put(.09,.282,'A short causal average removes the divergence and changes the emitted\n'
                  'power history. Recomputing the junction adds a term proportional to the\n'
                  'variance of the source density. The reserve survives at both tested lifetimes.',10.6)
    put(.09,.17,'A physical scatterer still has to produce the required waves, pay for switching\n'
                  'and account for reflections. Neither the flux at the expanding wall nor the\n'
                  'formation of visible matter follows from these angular bounds.',10.4,grey)
    finish()
