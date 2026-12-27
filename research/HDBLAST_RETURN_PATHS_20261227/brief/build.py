"""Render the four-page return paths report with Matplotlib 3.10.8."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

base = Path(__file__).resolve().parent.parent

ink,grey,teal,orange,rule,mist = '#123448','#405966','#00665E','#A53E19','#CADBD8','#EBF5F3'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey})
site='https://maldonado-research.github.io/HDblast/arrival/#return-paths'
repo='https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_RETURN_PATHS_20261227'
def put(x,y,s,size=11,c=ink,bold=False,**kwargs):
    fig.text(x,y,s,fontsize=size,weight='bold' if bold else 'normal',color=c,
             va='top',linespacing=1.45,**kwargs)
def page(n,tag,title):
    global fig
    fig=plt.figure(figsize=(8.27,10.8))
    put(.09,.948,'HDBLAST     /     '+tag,10,teal,True)
    put(.91,.948,'27 DECEMBER 2026',10,grey,True,ha='right')
    put(.088,.898,title,20,ink,True)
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

def para(y,s):
    put(.09,y,s,10.9)
def heading(y,s):
    put(.09,y,s,15,teal,True)
import numpy as np
from fractions import Fraction as F
from math import factorial

def check_taper():
    b=F("15.9")
    assert b*1410000==22419000 and F("1.1")*680000==748000
    tail=(b**4+4*b**3+12*b**2+24*b+24)/sum(b**i/factorial(i) for i in range(1,25))
    assert tail<F(".02") and F("1.1")**4/4<F(".367")
    assert 1-F(".397")/24>F(".983")>2*(F(".4745")-F(1,96))
    print("Common thermal taper, fraction > 0.983")
check_taper()
def line(y):
    fig.add_artist(mpl.lines.Line2D([.09,.91],[y,y],transform=fig.transFigure,lw=1,color=rule))
with PdfPages(base/'returns.pdf',metadata={'Title':'Can the shell reuse reflected radiation?',
            'Author':'Ricardo Maldonado','CreationDate':None,'ModDate':None}) as pdf:
    page(1,'THE EMITTING SHELL','Can the shell reuse reflected radiation?')
    para(.837,'In the HDblast model a hot surface sends radiation toward an expanding shell.\n'
              'Most of the radiation in a previous calculation reflected back to the inlet.\n'
              'Reusing that energy gives the wave another chance to leave.')
    heading(.717,'The return path itself weighs on the shell')
    para(.665,'While a wave travels it stores energy. Assume this energy contributes a third\n'
              'of its density to surface pressure. A long path can then exhaust the pressure\n'
              'allowance even if no radiation is lost and the source has unlimited power.')
    ax=axes([.116,.34,.78,.185])
    ax.set_xlim(0,65)
    ax.set_ylim(-.5,1.6)
    ax.set_yticks([])
    ax.set_xticks([0,10,20,30,40,50,60])
    ax.set_xlabel('Minimum flight time in millionths of a source time unit',labelpad=8)
    for y,left,title in [(1,8.17,'Frozen thermal spectrum'),(0,56,'Changing launch')]:
        ax.barh(y,65-left,left=left,height=.27,color=orange)
        ax.text(0,y+.28,title,fontsize=10.3,weight='bold',color=ink)
        ax.text(left+.9,y,str(left),fontsize=9.8,color='white',va='center',weight='bold')
    ax.plot([39.27],[0],'o',color=teal,ms=8)
    ax.text(38,-.08,'39.27',ha='right',color=teal,weight='bold')
    put(.09,.243,'Orange marks excluded delays. The green dot marks a prepared coherent example.',9.2,grey)
    para(.196,'The tests use different assumptions. Each sends every reflection into a line\n'
              'before reuse or disposal. Times are measured at the source, with light speed\n'
              'and the anti-de Sitter radius set to one. These are theoretical results.')
    finish()
    page(2,'TWO PRESSURE TESTS','Which delays fail?')
    heading(.816,'One fixed resonance per direction and class')
    para(.765,'Freeze the source at age 0.10001. The two energy lifetimes are 0.00016 and\n'
              '0.00032. Most frequencies are far from resonance, so each unit of outgoing\n'
              'power can require about 30 units of power in flight. Even allowing separate\n'
              'matching for each frequency, a delay of 0.00001 costs too much.')
    ax=axes([.117,.467,.775,.145])
    t=np.linspace(0,14,701)
    req=30.25*t-1.264*.001265*np.maximum(0,750*t-4000)
    ax.fill_between(t,243.5,req,where=req>=243.5,color='#F9E4D9')
    ax.axhline(243.5,c=grey,lw=1.3,ls='--')
    ax.text(.25,264,'Shell ceiling 243.5',fontsize=9.6,color=grey)
    ax.plot(t,req,c=orange,lw=2.6)
    ax.text(9.25,371,'Required minimum',fontsize=9.3,weight='bold',color=orange,ha='center')
    ax.set(xlim=(0,14),ylim=(0,440),yticks=[0,200,400])
    ax.set_xlabel('Flight time',labelpad=6)
    put(.09,.386,'Vertical axis shows stored energy divided by outgoing power. Both axes use millionths.',9.1,grey)
    heading(.316,'Changing controls and an arbitrary beam')
    para(.264,'Count the time each reflected wave must spend in the line during launch.\n'
              'For delays of 56 millionths or more, the required weighted inventory per\n'
              'power exceeds 244.20 millionths. The shell permits less than 244.05.\n'
              'The two branches must retain equal power and the prescribed total force.\n'
              'The direct coefficient squared in every row must stay at or below 0.032.')
    finish()
    page(3,'THE COST OF SORTING','Where did the apparent savings go?')
    para(.837,'A second proposal sends only selected reflections through a line of length\n'
              'π / 80,000 in source time. It needs many closely spaced resonances. For a\n'
              'frozen beam the rows and line fit when we treat frequency sorting as free.')
    heading(.713,'The selector must distinguish nearby waves')
    para(.66,'Two tones entering the same port beat against one another. When the sorter\n'
             'sends them to different ports, its internal energy must change to balance the\n'
             'power. The slower the beating, the larger the storage needed.')
    ax=axes([.108,.306,.78,.224])
    for y,caption,val,color in [(2,'All storage allowed',243.5,grey),
                               (1,'Sorter alone, wider separation',702,orange),
                               (0,'Sorter alone, original grid',1439,orange)]:
        ax.barh(y,val,color=color,height=.31)
        ax.text(0,y+.25,caption,fontsize=9.9,weight='bold')
        ax.text(val+25,y,('< ' if y==2 else '> ')+f'{val:g}',va='center',color=color,weight='bold')
    ax.set(yticks=[],xticks=[0,400,800,1200,1600],xlim=(0,1710),ylim=(-.36,2.65))
    ax.set_xlabel('Stored energy per outgoing power, in millionths',labelpad=7)
    para(.207,'These bounds use an upstream passive sorter, stationary inputs and separate\n'
             'routed ports at angular frequency separations of 640 or 312.5. A network\n'
             'that couples the sorter back to the resonators needs a separate calculation.')
    finish()
    page(4,'A CONDITIONAL ALTERNATIVE','Can both branches share the same wave?')
    para(.831,'In the equations a fixed splitter can divide one incoming wave equally. Give\n'
              'each half its own programmed phase and amplitude. After a very short return\n'
              'path, the two outputs can combine into one beam with the intended power\n'
              'and force through age 0.8. This avoids alternating narrow frequency bins.')
    heading(.69,'A measurable cost of getting the phase wrong')
    ax=axes([.133,.414,.75,.20])
    phase=np.linspace(0,np.pi,501)
    loss=100*np.sin(phase/2)**2
    assert np.max(abs(loss-50*(1-np.cos(phase))))<1e-12
    assert np.allclose(loss+100*np.cos(phase/2)**2,100)
    ax.plot(phase,loss,c=teal,lw=2.8)
    ax.set_xticks([0,np.pi/4,np.pi/2,3*np.pi/4,np.pi],['0°','45°','90°','135°','180°'])
    ax.set(xlim=(0,np.pi),ylim=(0,105),yticks=[0,50,100])
    ax.set_ylabel('Power lost to second port (%)',fontsize=9.5)
    ax.set_xlabel('Relative phase error at the final combiner',labelpad=7)
    ax.plot(np.pi/2,50,'o',color=orange)
    ax.text(np.pi/2-.11,57,'50% at 90°',ha='right',fontsize=10,weight='bold',color=orange)
    para(.316,'The return delay is at most 2 × 10⁻¹⁰. Before steering, circulating power exceeds\n'
              '28.5 times the required output at full power. Losing 1% each trip is too costly.\n'
              'The direct field alone carries over 95% of the required power in this test.')
    line(.213)
    para(.186,'The next test is whether a physical thermal source can prepare these phases\n'
              'and amplitudes while paying for control, reset and support. No visible plasma\n'
              'or higher-dimensional origin of the Big Bang has been established.')
    finish()
