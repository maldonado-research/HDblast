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
    text(.08,.949,'HDblast    /    FIRST AMPLIFICATION',10,teal,True)
    text(.92,.949,label+'      /      13 DEC 2026',9,muted,True,ha='right')
    rule(.92)
    text(.08,.894,title,21,navy,True)
    text(.08,.838,deck,11.3)
    rule(.073)
    text(.08,.056,'Ricardo Maldonado    •    Research calculations    •    DOI 10.5281/zenodo.25149814',8.2,muted)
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

with PdfPages(ROOT/'brief.pdf',metadata={'Title':'HDblast | Can the shell amplify its own electric field?', 'Author':'Ricardo Maldonado'}) as pdf:
    page(1,'GROWTH','The shell amplifies its electric field',
         'We send either of two signals into a contracting shell. The shell starts with\n'
         'a tiny magnetic seed and no electric field. The scalar, waves and charged states\n'
         'then evolve together. The calculation puts a deadline on the first rise in field\n'
         'strength without prescribing an electric pulse.')
    text(.08,.716,'When the accumulated drive first reaches each level',11,navy,True)
    ax=axes([.20,.462,.67,.195])
    for i,(start,special,end) in enumerate([(198,253,412),(224,285,479),(249,316,547)]):
        ax.plot([start,end],[2-i,2-i],lw=10,color='#b5d9d3',solid_capstyle='butt')
        ax.plot([start,special],[2-i,2-i],lw=10,color=teal,solid_capstyle='butt')
        ax.text(special,2-i+.19,str(special),color=teal,ha='center',size=9,weight='bold')
        ax.text(end+7,2-i,str(end),ha='left',va='center',size=9,weight='bold')
    ax.set_xlim(150,605)
    ax.set_ylim(-.41,2.65)
    ax.set_yticks([2,1,0],['10⁻⁹','10⁻⁸','10⁻⁷'])
    ax.set_xlabel('Conformal time since contact, in thousands',size=9,labelpad=5)
    text(.131,.674,'Short wave alone',9,teal,True)
    text(.42,.674,'Full range for any split of the seed',9,muted,True)
    note(.366,'What the bars mean',
         'The bars show bounds on the timing of a first crossing. For the highest level,\n'
         'the crossing is after 249,000 and by 547,000. Putting all the seed in the shorter\n'
         'wave brings the deadline forward to 316,000. No peak time is inferred.')
    note(.228,'How strong is the electric field?',
         'When the accumulated drive reaches 10⁻⁷, the combined electric amplitude\n'
         'exceeds 3.889 × 10⁻⁸ in model units. A fixed projection stays positive for at\n'
         'least 5,000 units of conformal time immediately before the crossing.')
    text(.08,.103,'Derivations    /    relative.md, onset.md and window.md',9,muted,True)
    save()

    page(2,'WORK','Where does the energy go?',
         'The scalar feeds the waves. We can now bound the work it supplies and detect\n'
         'a response in the charged field, including at low momentum. Some energy can\n'
         'be stored in reversible polarization. Establishing heat requires more information.')
    text(.08,.715,'A sustained electric signal before the highest crossing',11,navy,True)
    ax=axes([.177,.455,.70,.206])
    for n,(start,dy,col) in enumerate([(5000,1.5,muted),(1000,28,navy),(600,32.5,teal),(20,38,rust)]):
        ax.bar(n,dy,width=.57,color=col)
        ax.text(n,dy+1,str(dy),ha='center',size=10,weight='bold')
    ax.set_xticks([0,1,2,3],['5,000','1,000','600','20'])
    ax.set_ylim(0,46)
    ax.set_yticks([0,10,20,30,40])
    ax.set_xlabel('Length of interval ending at the crossing',size=9)
    ax.set_ylabel('Projection floor  /  10⁻⁹',size=9)
    note(.367,'The scalar does positive work',
         'By the crossing, the scalar supplies between 8.74 × 10⁻¹⁶ and 5.401 × 10⁻¹⁵\n'
         'comoving energy units. The electric energy then exceeds 14% of that work.\n'
         'The fraction compares two quantities within the wave calculation.')
    note(.226,'What the charges retain during the drive',
         'In each of the final thirty 20-unit windows, the mean excitation energy below\n'
         'momentum one exceeds 6.27 × 10⁻¹⁹. A count taken while the field is active\n'
         'does not determine how many particles survive after it switches off.')
    text(.08,.103,'Energy accounting    /    transfer.md, low.md and moving.md',9,muted,True)
    save()

    page(3,'ENERGY LIMITS','Too little energy in these two waves',
         'The electric signal grows, yet this channel takes only a tiny share of the scalar\n'
         'kinetic energy. We bounded the density of the waves and the charged field\n'
         'together. With this seed, the two waves and the charged field cannot dominate\n'
         'the energy budget during the late interval studied here.')
    text(.08,.709,'Upper limits relative to the scalar kinetic density',11,navy,True)
    ax=axes([.151,.469,.727,.18])
    ax.set_xscale('log')
    for i, val, label, color in [(2,3e-37,'At the crossing    < 3 × 10⁻³⁷',navy),(1,1.33e-17,'Late interval, either placement    < 1.33 × 10⁻¹⁷',teal),(0,1.24e-20,'Late interval, separated    < 1.24 × 10⁻²⁰',teal)]:
        ax.plot([1e-40,val],[i,i],color=color,lw=3)
        ax.scatter([val],[i],s=31,color=color)
        ax.text(1e-40,i+.2,label,color=color,size=9,weight='bold')
    ax.set(xlim=(1e-40,1),ylim=(-.35,2.53),yticks=[])
    ax.set_xticks([1e-40,1e-30,1e-20,1e-10,1],['10⁻⁴⁰','10⁻³⁰','10⁻²⁰','10⁻¹⁰','1'])
    ax.grid(axis='x',color=gray,lw=.7)
    ax.set_xlabel('Logarithmic scale. Equal density would be 1.',size=9)
    note(.371,'Where the bounds apply',
         'The late interval runs from rescaled time 300,000 to proper time 0.002. These\n'
         'are model clocks. The two patterns differ in where the wave maxima lie. Both\n'
         'use a fixed finite momentum cutoff and omit transport and collisions.')
    note(.228,'What remains open',
         'For the short-wave seed the two impulses cannot both reset by conformal time\n'
         '450,000 measured from contact. The field may still reverse. We have yet to follow\n'
         'the full decay or establish a higher-dimensional cause of the Big Bang.')
    text(.08,.103,'Bounds and physical limits    /    masswork.md, transfer.md and context.md',9,muted,True)
    save()
