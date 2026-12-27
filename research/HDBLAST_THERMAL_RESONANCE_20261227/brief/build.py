"""Render the four-page thermal resonance report with Matplotlib 3.10.8."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

base = Path(__file__).resolve().parent.parent

ink,grey,teal,orange,rule,mist = '#123448','#405966','#00665E','#A53E19','#CADBD8','#EBF5F3'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey})
site='https://maldonado-research.github.io/HDblast/arrival/#thermal-resonance'
repo='https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_THERMAL_RESONANCE_20261227'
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

with PdfPages(base/'thermal.pdf',metadata={'Title':'Can thermal radiation drive the resonators?',
            'Author':'Ricardo Maldonado','CreationDate':None,'ModDate':None}) as pdf:
    page(1,'SOURCE PHYSICS','Can thermal radiation drive the resonators?')
    para(.833,'A hot surface sends a pulse toward an expanding shell in five-dimensional\n'
              'anti-de Sitter space. In the model, the source must supply both the power and\n'
              'the force of that pulse. Can the resonators do both if we let the beam change?')
    heading(.710,'Even a different beam shape falls short')
    para(.661,'Oblique rays carry less forward momentum per unit of energy. Giving more\n'
              'weight to those rays lets us test the power and force together. The source has\n'
              'to increase its weighted store, yet its available heat forces a decrease.')
    put(.09,.551,'Energy lifetimes 0.00016 and 0.00032 in source time, with light speed and the anti-de Sitter radius set to one.',8.4,grey)
    ax=axes([.12,.38,.76,.125])
    for y, name, value, color in [(1,'Required at age 0.5195',3.72,teal),
                                  (0,'Available at most',3.38,orange)]:
        ax.barh(y,value,height=.64,color=color)
        ax.text(.095,y,name,va='center',color='white',fontsize=10.8,weight='bold')
        ax.text(value+.057,y,('> ' if y else '< ')+str(value),va='center',color=ink,weight='bold')
    ax.set_xlim(0,4.47)
    ax.set_yticks([])
    ax.set_xticks(range(5))
    ax.set_xlabel('Weighted stored energy per unit area   × 10⁻⁸',color=grey,labelpad=7)
    put(.09,.291,'At age 0.10001 the weighted store is below 3.68 in these units. The allowed\n'
                  'change is below −0.30, even with short smoothing of the launch.',10,grey)
    heading(.215,'What this excludes')
    para(.17,'The result assumes the specified couplings, two equal output powers, local\n'
             'thermal inputs and storage that preserves direction. It holds for any number of\n'
             'parallel resonators of that kind. It provides no evidence of a cosmic blast.')
    finish()

    page(2,'THERMAL CORRELATION','Why a large correlation was misleading')
    para(.835,'Retaining alternating frequency bands makes a delayed thermal copy briefly\n'
              'line up with the input. Near a delay of 0.00003927 the normalized correlation\n'
              'reaches about 0.637 after phase adjustment. A resonator samples many delays.')
    ax=axes([.155,.518,.73,.16])
    # Reproduce the aligned thermal return directly from the mode list.
    freq=1/(1.8*(1.1e-8)**(1/3))
    n=np.arange(2,int(22560000/freq)+3)
    omega=freq*np.sqrt(n*n-1)
    ok=(omega>=680000)&(omega<=22560000)&((omega//80000)%2==0)
    modes=omega[ok]
    wt=(n[ok]*modes)**2/np.expm1(modes/1350000)
    wt/=wt.sum()
    t=np.sort(np.r_[np.linspace(0,92,601),np.pi/80000*1e6])
    val=np.array([np.sum(wt*np.cos((modes-5320000)*v*1e-6)) for v in t])
    ax.plot(t,val,color=teal,lw=1.6)
    ax.axhline(0,color=grey,lw=.7)
    ax.annotate('First return',xy=(39.27,.637),xytext=(50,.79),color=ink,
                arrowprops={'arrowstyle':'->','color':ink},fontsize=10)
    ax.set(xlim=(0,92),ylim=(-.55,1.05),ylabel='Real correlation',xlabel='Delay in millionths of model time')
    put(.09,.433,'Frozen example with temperature 1,350,000, direction coordinate 1.1 × 10⁻⁸,\n'
                 'lower cutoff 680,000 and fast pole centered at 5,320,000.',9.7,grey)
    heading(.349,'A separate calculation starts from empty')
    para(.302,'The temperature and input power now change with source age. We give each\n'
              'carrier one random amplitude for the entire run, propagate both outputs and\n'
              'count stored energy. At age 0.10001 the fast and slow paths send only 3.40%\n'
              'and 3.30% of incident power. More than 96% returns to each inlet.')
    para(.157,'The delayed copies still correlate at about 0.637. The actual direct and resonant\n'
              'fields correlate at 0.0514 and 0.0367. This example assumes a particular\n'
              'history of phases. Temperature alone cannot determine that history.')
    finish()

    page(3,'FREQUENCY SELECTION','Would more resonances help?')
    para(.831,'Give each stationary thermal carrier its best available center frequency. Each\n'
              'carrier takes one path with a single resonance. Allow a direct field carrying up\n'
              'to 4.008% of the required output power when considered alone.')
    n=np.arange(200,601)
    a=n*(4.82/11.54)*.000192
    def limit(k):
        b=k*n/444
        return a+b*np.arctan((1-a)/b)
    f,s=limit(1.026396),limit(.552021)
    need=.5/f+.5/s-.04008*np.maximum(3.33/f,2.53/s)
    assert n[need>1.264].max()==444
    ax=axes([.167,.487,.705,.199])
    ax.fill_between(n,need,1.264,where=need>1.264,color='#f8e3d7')
    ax.plot(n,need,color=orange,lw=2.2)
    ax.axhline(1.264,color=teal,lw=1.6)
    ax.text(205,1.17,'Supply ceiling  1.264',color=teal,weight='bold',fontsize=10)
    ax.text(325,1.84,'Required input exceeds\nthis curve',color=orange,weight='bold',fontsize=10)
    ax.scatter([444],[need[244]],color=ink,s=30,zorder=3)
    ax.annotate('444',xy=(444,need[244]),xytext=(475,1.48),color=ink,
                arrowprops={'arrowstyle':'->','color':ink})
    ax.set(xlim=(200,600),ylim=(1.04,2.15),xlabel='Available centers per direction and class',ylabel='Input ÷ target output')
    put(.09,.409,'Stationary thermal spectrum, temperature at least 1,350,000 in model units.\n'
                  'This bound grants ideal frequency selection and a fixed response.',10,grey)
    heading(.322,'Three separate counts')
    para(.27,'The curve excludes 444 or fewer centers. It leaves 445 open. Over the wider\n'
             'temperature range starting at 680,000, a separate bound excludes 200.\n'
             'For a changing launch with the prescribed control and a limit on unequal-time\n'
             'correlations, a uniform capacity must reach 1,667 complex amplitudes per\n'
             'harmonic copy and species. That last count concerns internal states, so it\n'
             'cannot be read off the curve.')
    finish()

    page(4,'INTERPRETATION','Where the energy goes')
    heading(.824,'Stored energy changes the available heat')
    para(.779,'The source supports its own gravity. Part of its energy holds the surface under\n'
              'stress, and part is radiation waiting to escape. Both reduce the thermal energy\n'
              'available to supply the next rays. Stored radiation contributes one third of\n'
              'its energy density to surface pressure in this model.')
    para(.64,'An independent integration reproduced the shortage. In a sensitivity test,\n'
             'granting the entire surface density as heat removed the contradiction from\n'
             'the calculation. That change does not establish a working source.')
    heading(.528,'Can the source redirect the radiation?')
    para(.48,'For the original angular pattern, at least 0.84% of emitted energy over ages\n'
             '0.10001 to 0.10401 must appear as excess incident energy above local limits.\n'
             'Unused input at another angle could in principle supply some of that energy.')
    para(.363,'At fixed harmonic degree, changing frequency changes direction. A one-pass\n'
              'converter confined to the cone, conserving or losing quanta, cannot close the\n'
              'gap if every larger-to-smaller frequency ratio is at most 1.004. Larger shifts\n'
              'need a new calculation including their work and normal momentum.')
    heading(.224,'The next physical test')
    para(.178,'Track the returning field through a second encounter. Include its delay, heat,\n'
              'momentum and correlations with the outgoing wave. The source calculations\n'
              'leave particle creation, plasma equilibration and cosmological evidence open.')
    finish()
