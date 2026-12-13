"""Illustrated summary from the archived data."""
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ROOT=Path(__file__).resolve().parent
navy='#132c46'
teal='#007669'
rust='#ba471d'
muted='#41586e'
gray='#d9e4eb'
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'font.size':10,'axes.edgecolor':gray,'axes.axisbelow':True,
                     'axes.labelcolor':muted,'text.color':navy,'xtick.color':muted,'ytick.color':muted,
                     'pdf.fonttype':42,'lines.linewidth':2.25})
def read(name):
    return json.loads((ROOT/(name+'.json')).read_text())
def text(x,y,s,size=11,color=navy,bold=False,**kw):
    fig.text(x,y,s,va='top',size=size,color=color,weight='bold' if bold else 'regular',
             linespacing=1.44,**kw)
def rule(y):
    fig.add_artist(plt.Line2D([.08,.92],[y,y],transform=fig.transFigure,lw=1,color=gray))
def page(n,label,title,deck):
    global fig
    fig=plt.figure(figsize=(8.5,11))
    text(.08,.949,'HDblast    /    AFTER CONTACT',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25144818',8.2,muted)
    text(.92,.056,str(n)+' / 3',8.2,muted,True,ha='right')
def note(y,h,s):
    text(.08,y,h,12.3,teal,True)
    text(.08,y-.039,s,10.5)
def axes(pos):
    a=fig.add_axes(pos)
    a.grid(axis='y',color=gray,linewidth=.75)
    a.tick_params(length=0,pad=6,labelsize=9)
    return a
def save():
    pdf.savefig(fig)
    plt.close(fig)

data=read('numeric')
with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | How stable is the electric field after first contact?', 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'COUPLED EVOLUTION','What changes the early electric field?',
         'After first contact, the motion of the shell, the two waves and the charged field\n'
         'all affect one another. We compared their evolution through 20,000 units of\n'
         'conformal time. The electric field barely changes as we add more momenta.\n'
         'Changing how the current is normalized has a much larger effect.')
    text(.08,.715,'Change relative to the electric field strength at the end of the interval',11,navy,True)
    ax=axes([.125,.47,.75,.197])
    ax.set_xscale('log')
    ax.set_xlim(.00008,.50)
    ax.set_ylim(0,2)
    ax.set_yticks([])
    ax.set_xticks([.0001,.001,.01,.1],['0.0001%','0.001%','0.01%','0.1%'])
    ax.minorticks_off()
    ax.grid(axis='x',color=gray,lw=.7)
    ax.annotate('',xy=(.000092,1.55),xytext=(.00056,1.55),
                arrowprops={'arrowstyle':'-|>','lw':2,'color':teal})
    ax.scatter([.00056],[1.55],color=teal,s=50)
    ax.plot([.192,.217],[.54,.54],lw=5,solid_capstyle='round',color=rust)
    ax.text(.0008,1.55,'Below 0.00056%    /    Vary cutoff, placement or state',size=9.3,color=teal,
            ha='left',va='center',weight='bold')
    ax.text(.135,.54,'0.192% to 0.217%    /    Change reference before calibration',
            size=9.3,color=rust,ha='right',va='center',weight='bold')
    text(.125,.422,'Logarithmic scale. Each tick is ten times the preceding value.',8.7,muted)
    note(.374,'What the two bounds mean',
         'The first compares the two electric coefficients throughout the interval, with the\n'
         'same seed, incident signal and normalization. The second compares terminal\n'
         'field strengths after changing the reference momentum and recalculating the\n'
         'state and motion. The lower limit is over 340 times the first upper limit.')
    note(.216,'Where the result applies',
         'For both spatial patterns the momentum cutoff ranges from 100 million to\n'
         '25 billion in model units. The lower limit drops to 4 million for separated peaks.\n'
         'The proof concerns an early interval before the large pulses in previous runs.')
    text(.08,.103,'Equations and bounds    /    history.md, refine.md and compare.md',9,muted,True)
    save()

    page(2,'ENERGY TRANSFER','Does electric work mean heating?',
         'An electric field can store energy in a reversible response of the charged field.\n'
         'How much counts as work by the electric field depends on where that response\n'
         'is included in the equations. We tested three choices, solving the initial state\n'
         'and evolution consistently each time.')
    text(.08,.708,'Signed work as a percentage of final electric energy',11,navy,True)
    ax=axes([.305,.474,.565,.188])
    ax.set_xlim(-.047,.20)
    ax.set_ylim(-.55,2.55)
    ax.axvline(0,color=navy,lw=1)
    ax.set_xticks([0,.05,.1,.15,.20],['0%','0.05%','0.10%','0.15%','0.20%'])
    ax.set_yticks([2,1,0],['Reference 1','Contact mass','Static match'])
    for row,l,r,col,label,tx in [(2,.1698,.1748,teal,'+0.1698% to +0.1748%',.015),
                                  (1,-.0244,-.0191,rust,'−0.0244% to −0.0191%',.015),
                                  (0,-.0024,.0024,navy,'−0.0024% to +0.0024%',.015)]:
        ax.plot([l,r],[row]*2,lw=5,solid_capstyle='butt',color=col)
        ax.text(tx,row,label,va='center',fontsize=9.3,weight='bold',color=col)
    note(.398,'Why the reported sign can reverse',
         'The first two tests keep the trial charge fixed while changing a reference scale.\n'
         'This changes the low-frequency response. The sign reversal shows why one must\n'
         'match that response before interpreting the direction of energy transfer.')
    note(.256,'What remains after matching',
         'We fixed two coefficients, one for the electric current and one for the response\n'
         'to a changing mass. The reference scale then drops out of the equations. The\n'
         'remaining work can have either sign within a narrow bound. We still need a\n'
         'physical calibration and a way to measure irreversible energy redistribution.')
    text(.08,.103,'Every bar is an analytical bound. See sensitivity.md and calibration.md.',9,muted,True)
    save()

    page(3,'LINEAR TEST','A stable range can hide an instability',
         'We also studied a simpler model with the mass held fixed and no further drive\n'
         'after the magnetic seed. It permits a much longer comparison. The computed\n'
         'responses at momentum radii of 100 million and 25 billion are so close that\n'
         'their difference fits inside the plotted markers.')
    text(.08,.711,'Wave acceleration relative to its initial value',11,navy,True)
    ax=axes([.18,.468,.687,.192])
    ax.set_xscale('log')
    for j,col in [(2,navy),(3,teal)]:
        row=data['rows'][j]
        ax.scatter(data['eta'][1:],row['normalized'][1:],s=42 if j==2 else 12,
                   color='white' if j==2 else col,edgecolors=col,linewidths=1.1)
    ax.set_xticks([1e-8,1e-5,1e-2,10,10000,1e6],['10⁻⁸','10⁻⁵','0.01','10','10,000','10⁶'])
    ax.set_ylim(.974,1.002)
    ax.set_yticks([.975,.98,.985,.99,.995,1])
    ax.set_xlabel('Conformal time, logarithmic scale',size=9,labelpad=5)
    note(.368,'What is stable',
         'The two normalized accelerations differ by less than 1.8 × 10⁻¹⁰ through time\n'
         '906,000. The proof covers the gaps between samples. It applies to the original\n'
         'prepared state in the linear equation.')
    note(.236,'What fails if we extrapolate',
         'Far outside that range, near a formal cutoff of 1.33 × 10²⁸⁰, the equation becomes\n'
         'singular. Preparing one pure oscillation avoids the growing term for a free seed.\n'
         'Later forcing can excite it again. This instability supplies no evidence for a blast\n'
         'or for an extra dimension. The nonlinear limit at positive time remains open.')
    text(.08,.103,'Linear checks    /    numeric.md, spectral.md, continuum.md and modes.md',9,muted,True)
    save()
