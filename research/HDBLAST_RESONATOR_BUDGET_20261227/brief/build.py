"""Render the four-page resonator report with Matplotlib 3.10.8."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

base = Path(__file__).resolve().parent.parent

ink,grey,teal,orange,rule,mist = '#123448','#405966','#00665E','#A53E19','#CADBD8','#EBF5F3'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey})
site='https://maldonado-research.github.io/HDblast/arrival/#resonators'
repo='https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_RESONATOR_BUDGET_20261227'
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
with PdfPages(base/'resonators.pdf',metadata={'Title':'Can the resonators load fast enough?',
            'Author':'Ricardo Maldonado','CreationDate':None,'ModDate':None}) as pdf:
    page(1,'SOURCE PHYSICS','Can the resonators load fast enough?')
    para(.831,'A pulse in the HDblast model leaves a self-gravitating surface. If radiation\n'
              'waits inside before it can escape, its pressure matters. How much can the\n'
              'source hold while keeping the prescribed beam and enough steering energy?')
    heading(.710,'The longer setting fails with a reflecting inlet')
    para(.660,'An ideal store needs 240 units of energy per unit of output power. The shell\n'
              'permits less than 243.5. A passive resonator with no direct transmission needs\n'
              'more than 299.6 to overcome reflection, even with favorable interference.')
    ax=axes([.12,.337,.775,.19])
    for j,(label,num,c) in enumerate([('Passive resonators need over',299.616,orange),
            ('Shell permits less than',243.5,grey),('Ideal store needs',240,teal)]):
        ax.barh([j],[num],height=.38,color=c,zorder=2)
        ax.text(0,j+.34,label,weight='bold',fontsize=10)
        ax.text(num+4,j-.07,f'{num:.1f}',color=c,weight='bold',fontsize=10)
    ax.set(xlim=(0,345),ylim=(-.46,2.75),yticks=[],xticks=[0,100,200,300])
    ax.axvline(243.5,color=ink,lw=.9,ls='--',zorder=3)
    ax.grid(axis='x',color=rule)
    put(.12,.294,'Stored energy divided by output power, in millionths of the model time unit.',9.5,grey)
    heading(.231,'How to read this result')
    para(.186,'The two branches emit equally with energy lifetimes 0.00016 and 0.00032.\n'
             'The test starts at age 0.10001. Times use the anti-de Sitter radius with light\n'
             'speed one. This is a test of a proposed source. No cosmic event was observed.')
    finish()

    page(2,'RETURNING ENERGY','Why reflection takes up space')
    para(.831,'The incoming wave would return to the source if the resonator were empty.\n'
             'A wave leaking back from inside can cancel part of that reflection. The\n'
             'resonator must hold enough energy for both this wave and the outward beam.')
    heading(.706,'A lower bound from energy conservation')
    para(.654,'Let X be incident power, L backward leakage alone, J outward power, B stored\n'
              'energy and W drive power. The least reflected power allowed by interference\n'
              'is the square of the difference of the two incoming and leaking amplitudes.')
    put(.145,.544,r"$B^{\prime}\leq 2\sqrt{XL}-L-J+W,\qquad B\geq\tau(1.5J+L).$",15,teal)
    para(.467,'The second inequality uses two independent release channels with lifetimes\n'
             'τ and 2τ. All available thermal modes in the launch cone supply at most\n'
             '1.264 times J. The outgoing current rises over the test interval.')
    heading(.346,'What extra power would have to do')
    para(.295,'With no drive, integration forces B above 1.8726 τJ at the start. This rules\n'
              'out shorter lifetimes of 0.0001301 or more. At 0.00016, even recovering\n'
              'energy within the short interval below leaves a large net cost.')
    put(.09,.182,'> 68.9%',18,orange,True)
    put(.508,.182,'> 66.6%',18,orange,True)
    put(.09,.136,'Peak drive / output power\nAges 0.10001 to 0.10401',9.6,grey)
    put(.508,.136,'Net drive / emitted energy\nAges 0.10001 to 0.10051',9.6,grey)
    finish()

    page(3,'A DIFFERENT INLET','Can a faster switch fit?')
    para(.831,'A second model uses pairs of equal-frequency oscillators to transfer energy\n'
              'from one hot input into an empty channel. The coupling starts and ends at\n'
              'zero. Each pair can split its energy without net work during the switch.')
    heading(.700,'A few slow oscillators hold the whole batch back')
    para(.646,'Assume a common mixing time per batch. With the original low-frequency\n'
              'carriers, even energy that will eventually be admitted exceeds the spare\n'
              'inventory allowed at launch. The other output returns locally.')
    ax=axes([.101,.382,.80,.151])
    ax.set(xlim=(0,1),ylim=(0,3.2))
    ax.axis('off')
    for j,fields in enumerate([('Programmed batch','Original','Faster'),('Lowest frequency','136,000','680,000'),
                             ('Mixing time × 10⁶','> 4.5','2.1'),('Inventory test','Fails','Fits')]):
        y=2.97-.82*j
        ax.plot([0,1],[y-.38,y-.38],color=rule,lw=.85)
        for x,v in zip([.012,.478,.783],fields):
            ax.text(x,y,v,va='center',fontsize=10.3,weight='bold' if j==0 or j==3 else 'normal',
                     color=(ink if j!=3 or x<.2 else orange if x<.65 else teal))
    put(.105,.353,'Angular frequencies use inverse model time. The new band excludes the slowest carriers.',9,grey)
    heading(.286,'The cost moves to preparation')
    para(.232,'The faster bank holds all admitted and returning energy plus idle radiation.\n'
              'Its reserve surplus exceeds 1.50 × 10⁻⁸ in surface density units. To realize it,\n'
              'the source would need to prepare independent batches for future handoffs,\n'
              'account for entropy during reset and support the hardware stress.')
    finish()

    page(4,'ALTERNATIVES AND TESTS','What could change the conclusion?')
    heading(.817,'1    Send different channels on different paths')
    para(.760,'Fixed delay lines transmit directly after a flight time. They avoid the reflected\n'
             'inlet. At the same supplied input, one construction changes the outgoing\n'
             'angular distribution by less than 0.162 parts per million at each age from\n'
             '0.52 through 0.80. Its emitted power changes slightly.')
    para(.624,'That example assumes 16,777,216 independent shares per carrier class and\n'
             'negligible hardware stress. It predicts a last arrival for an impulse, whereas\n'
             'the ideal exponential law has a tail extending indefinitely.')
    heading(.496,'2    Test the shorter lifetime independently')
    para(.443,'The pressure test leaves 0.00010 open. If the initially empty device loads\n'
             'linearly from the specified thermal covariance and preserves each angular\n'
             'harmonic, a uniform limit of 36 complex states per harmonic copy and species\n'
             'is too small. A direct count gives a required cap of at least 37.')
    heading(.283,'3    Test one complete source')
    para(.229,'Evolve a finite set of incoming thermal waves through preparation, switching,\n'
             'return and reset. Track frequency changes and the resulting angles together.\n'
             'Then recalculate the shell response. The results here leave the received\n'
             'signal, visible plasma formation and the origin of the Big Bang open.')
    finish()
