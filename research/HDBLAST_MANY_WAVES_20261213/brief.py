"""Illustrated summary from the archived data."""
from pathlib import Path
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
def text(x,y,s,size=11,color=navy,bold=False,**kw):
    fig.text(x,y,s,va='top',size=size,color=color,weight='bold' if bold else 'regular',
             linespacing=1.44,**kw)
def rule(y):
    fig.add_artist(plt.Line2D([.08,.92],[y,y],transform=fig.transFigure,lw=1,color=gray))
def page(n,label,title,deck):
    global fig
    fig=plt.figure(figsize=(8.5,11))
    text(.08,.949,'HDblast    /    MANY WAVES',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25150904',8.2,muted)
    text(.92,.056,str(n)+' / 4',8.2,muted,True,ha='right')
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

with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Can more waves reverse the contraction?', 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'CONTRACTION','Can more waves reverse the contraction?',
         'The incoming pulse strikes a shell that is already shrinking. Both archived\n'
         'signals leave it contracting at the last available sample. The result holds for\n'
         'any finite set of the modeled waves, including both signs of curl. It does not\n'
         'require the waves or charged particles to absorb little energy.')
    text(.08,.716,'How far the evidence extends',11,navy,True)
    ax=axes([.10,.489,.79,.18])
    for j,t,label,color in [(2,.002,'Earlier interval',navy),(1,.00614,'Full records',teal),(0,.0145,'Conditional continuation',rust)]:
        ax.barh(j,t,height=.23,color=color)
        ax.text(0,j+.24,label,weight='bold',fontsize=9,color=color)
        ax.text(t+.00012,j,f'{t:.5f}',va='center',color=color,fontsize=9,weight='bold')
    ax.set(xlim=(0,.0168),ylim=(-.45,2.8),yticks=[],xticks=[0,.004,.008,.012,.016])
    ax.grid(axis='x',color=gray,linewidth=.7)
    ax.set_xlabel('Proper time from contact in model units',size=9,labelpad=5)
    note(.375,'What the full records establish',
         'The four input files end between 0.00613 and 0.00614. At each endpoint the\n'
         'expansion rate H is below −0.013058. A negative rate means the radius is still\n'
         'falling. Each bar shows how long a guarantee holds.')
    note(.228,'What requires an assumption',
         'If the total incident energy integral from contact through 0.0145 stays at or\n'
         'below 0.01313 and the same equations hold, the shell continues to shrink and\n'
         'the scalar cannot reach the top of its potential by that time.')
    text(.08,.102,'Global estimates    /    model.md and turn.md',9,muted,True)
    save()

    page(2,'TURNING POINT','A narrow window for a future bounce',
         'To begin expanding, the shell must first reach zero expansion rate. At that\n'
         'instant gravity, pressure and the energy of the scalar must satisfy the same\n'
         'equation. Even allowing the most favorable contribution from the charges,\n'
         'only part of the scalar potential can support a turn on the branch shown.')
    text(.08,.716,'Possible scalar positions at a first turn',11,navy,True)
    ax=axes([.16,.489,.735,.18])
    v=[i/1000 for i in range(1501)]
    pot=[.01272*x*x*(3-2*x) for x in v]
    ax.axvspan(.788,1.19,color='#d6efe9')
    ax.plot(v,pot,color=navy,lw=2.4)
    ax.axhline(.01125,ls='--',color=rust,lw=1.2)
    ax.text(.015,.0118,'Minimum required',size=9,color=rust,weight='bold')
    ax.text(.989,.004,'Still possible',size=9,color=teal,weight='bold',ha='center')
    ax.set(xlim=(0,1.5),ylim=(0,.0145),xticks=[0,.5,.788,1,1.19,1.5],yticks=[0,.005,.010])
    ax.set_ylabel('Potential energy density',size=9)
    ax.set_xlabel('Scalar position relative to the crest',size=9)
    note(.375,'What the position test rules out',
         'The scalar must lie between 0.788 and 1.19 times its crest position. Motion\n'
         'and flux narrow the shaded band. The test assumes the plotted branch, the\n'
         'same equations and a radius at least 0.0001 times its initial value.')
    note(.228,'A stronger limit from the contraction already reached',
         'If the potential stays between zero and its peak during the final approach,\n'
         'a turn requires 94.01% to 98.31% of the initial radius and more than 2.72817\n'
         'proper units after the input ends. No such trajectory has been established.')
    text(.08,.102,'Necessary conditions    /    turn.md, Sections 3 and 4',9,muted,True)
    save()

    page(3,'SPECTRUM','Growth and the available energy',
         'All 635 positive curl modes from index 3 through 12 can be included together.\n'
         'The electric amplitude grows by a factor above 11 million from an extremely\n'
         'small value at time 20,000 to the drive threshold. That alone says little about\n'
         'the energy available to heat a universe.')
    text(.08,.716,'How long is the sector guaranteed to stay below 1%?',11,navy,True)
    ax=axes([.17,.485,.727,.19])
    vals=[906,906,906,851,796,752,715,683,656,632]
    ax.bar(list(range(3,13)),vals,color=[teal]*3+[navy]*7,width=.73)
    for i,y in enumerate(vals):
        ax.text(i+3,y+29,str(y),fontsize=8,ha='center',weight='bold')
    ax.set(ylim=(0,1020),yticks=[0,300,600,900],xticks=range(3,13))
    ax.set_ylabel('Conformal time, thousands',size=9)
    ax.set_xlabel('Highest positive curl index retained, starting from 3',size=9)
    note(.375,'The denominator is the incident integral through proper time 0.002',
         'The bars compare instantaneous wave and charged density to that fixed input.\n'
         'Teal covers the whole interval. For all 47 modes through index 5, a tighter\n'
         'ceiling is 0.124%. The end of a bar means the guarantee ends.')
    note(.228,'The charged field responds',
         'With the fixed logarithmic subtraction, cumulative electric work is positive\n'
         'on average near the crossing. This can include reversible polarization. Local\n'
         'charged states omit transport, magnetic deflection and collisions.')
    text(.08,.102,'Wave and charged states    /    growth.md, spectrum.md and polarization.md',9,muted,True)
    save()

    page(4,'SOURCE TEST','Can we tell the inputs apart?',
         'In model units, subtract the expansion rate from total shell density. The\n'
         'resulting quantity X has an evolution equation in which reflected power\n'
         'cancels. Four readings can separate the two supplied signals even with an\n'
         'unknown positive gain, offset and linear drift on the reported clock.')
    text(.08,.716,'Signed score from four readings',11,navy,True)
    ax=axes([.135,.498,.756,.156])
    for j,x,y,c,label in [(1,-.000152,-.000130,navy,'Signal 0'),(0,.000134,.000154,teal,'Signal 1')]:
        ax.annotate('',xy=(y*1e6 if j==0 else x*1e6,j),xytext=(x*1e6 if j==0 else y*1e6,j),
                    arrowprops=dict(arrowstyle='->',lw=2.6,color=c))
        ax.text(-142 if j==1 else 142,j+.28,label,color=c,fontsize=10,weight='bold',ha='center')
    ax.axvline(0,color=rust,lw=1.4)
    ax.text(0,1.39,'Decision at zero',ha='center',color=rust,size=9)
    ax.grid(axis='x',color=gray,linewidth=.7)
    ax.set(xlim=(-178,178),ylim=(-.45,1.7),yticks=[],xticks=[-130,0,130])
    ax.set_xlabel('Score before noise in millionths of the gain',size=9)
    note(.378,'A bounded error test',
         'Use the simple weights in contrast.md. Contact is known and the other three\n'
         'times may each shift by up to 1,000 rescaled units. The sign survives input\n'
         'errors of 0.00013 per reading. No detector noise level was measured.')
    note(.228,'What this leaves open',
         'Different sources can impose the same incoming signal. A test of higher\n'
         'dimensions needs an additional independent prediction from the source.\n'
         'These internal checks have yet to receive external peer review.')
    text(.08,.102,'Inputs and interpretation    /    contrast.md and context.md',9,muted,True)
    save()
