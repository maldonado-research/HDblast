"""Three-page data brief. Rebuild with matplotlib."""
import json
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

HERE=Path(__file__).resolve().parent
RAW=HERE.parent/'raw'
ink='#132d41'
muted='#415c70'
teal='#006d68'
ochre='#b44624'
gray='#dbe5ec'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,
                     'xtick.color':muted,'ytick.color':muted,'axes.labelcolor':muted,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':gray,'axes.axisbelow':True,'font.size':10})
def txt(x,y,s,size=11,c=ink,b=False,**kwargs):
    fig.text(x,y,s,va='top',color=c,weight='bold' if b else 'normal',fontsize=size,
             linespacing=1.48,**kwargs)
def line(y):
    fig.add_artist(plt.Line2D([.08,.92],[y,y],transform=fig.transFigure,color=gray,lw=1))
def page(i):
    global fig
    fig=plt.figure(figsize=(8.5,11))
    txt(.08,.949,'HDblast   /   CLOUD 5                                      RESEARCH NOTE     12 DEC 2026',10,teal,True)
    line(.919)
    line(.072)
    txt(.08,.057,'Maldonado research  •  Model calculations  •  Cloud 5  DOI 10.5281/zenodo.25134675',8,muted)
    txt(.92,.057,f'{i} / 3',8,muted,True,ha='right')
def row(y,labels,xs,colors,b=False):
    for s,x,c in zip(labels,xs,colors): txt(x,y,s,10.2,c,b)
def read(name):
    return json.loads((RAW/(name+'.json')).read_text())

with PdfPages(HERE/'HDblast_Cloud_5.pdf',metadata={'Title':'HDblast Cloud 5 | The first climb'}) as pdf:
    page(1)
    txt(.08,.893,'The waves take too much energy',23,ink,True)
    txt(.08,.837,'An incoming pulse pushes a field toward a barrier. In these simulations,\nspatial waves grow by drawing energy from that field. The field slows\nand turns back after covering about 31% of the distance to the crest.',12)
    txt(.08,.735,'Where the energy goes in pulse 0',14,ink,True)
    txt(.08,.704,'Final part of the first climb   /   energy density in model units',9.5,muted)
    d=np.load(HERE/'drive_0.npz')
    t=1000*d['trace_t']
    ax=fig.add_axes([.15,.478,.74,.181])
    ax.grid(axis='y',color=gray)
    ax.plot(t,.5*d['u']**2,color=ink,lw=2.7,label='Field motion')
    ax.plot(t,d['r'],color=teal,lw=2.7,label='Wave')
    ax.set(xlim=(2.50,2.875),ylim=(-.00015,.0114),xticks=[2.50,2.60,2.70,2.80,2.86],
           yticks=[0,.0025,.005,.0075,.01],yticklabels=['0','0.0025','0.0050','0.0075','0.0100'])
    ax.set_xlabel('Time since first contact   (thousandths of a model time unit)',labelpad=7,fontsize=9)
    ax.tick_params(length=0,pad=5,labelsize=9)
    ax.axvline(float(d['t_gate'])*1000,ls=':',lw=1.4,color=ochre)
    ax.text(2.577,.0057,'Energy target reached',fontsize=9,color=ochre)
    ax.text(2.694,.009,'Field motion',color=ink,weight='bold',fontsize=10)
    ax.text(2.746,.0011,'Wave',color=teal,weight='bold',fontsize=10)
    txt(.08,.407,'The wave passes the target long before the field stops. The chart omits the field’s\npotential energy, the reflected pulse and work due to contraction. The solver includes all three.',9,muted)
    xs=[.08,.223,.463,.693]
    row(.345,['Pulse','Target time','Reversal time','Distance covered'],xs,[muted]*4,True)
    line(.322)
    for m in range(2):
        r=read(f'primary-{m}-16384')
        row(.309-m*.032,[str(m),f"{r['gate']['t']:.7f}",f"{r['end']['t']:.7f}",
                           f"{100*r['end']['phi']/.0012:.2f}%"],xs,[ink,ink,ink,teal],True)
    line(.248)
    txt(.08,.225,'What the target means',13,ink,True)
    txt(.08,.189,'It is the energy of one starting gas in the previous study, 0.01% of the field’s\nkinetic energy at a later comparison time in the cold run. All 22 growing-wave\ntests reached it and reversed. The six controls crossed without reaching it.\nThe calculation starts with a tiny classical wave. It does not create a hot gas.',10.4)
    pdf.savefig(fig);plt.close(fig)
    page(2)
    txt(.08,.893,'When would the gas have to form?',22,ink,True)
    txt(.08,.839,'A second test lets the waves shed energy into a separate reservoir.\nAcross 30 trials, no case both stored the target by the comparison time\nand crossed the crest with the same wave dynamics.',11.8)
    txt(.08,.735,'What changes if the stored energy suddenly becomes heat?',13,ink,True)
    txt(.08,.697,'At a selected damping strength of 290,000, both pulses store enough energy.\nWe then replace the wave and reservoir with a hot gas at a chosen delay.\nThe energy stays the same at the switch. The law slowing the field changes.',10.6)
    times=[.002,.00225,.0023125,.002375,.0025]
    xs=[.08,.39,.667]
    row(.59,['Delay after comparison','Pulse 0','Pulse 1'],xs,[muted]*3,True)
    line(.564)
    for k,s in enumerate(times):
        rr=[]
        for m in (0,1):
            data=read(f'timing-{m}-16384')
            x=next(x for x in data['grid']+data['bisection'] if abs(x['delay']-s)<1e-14)
            assert x['thermal']['screen']==x['crest']
            rr.append(bool(x['crest']))
        if k==2:
            fig.add_artist(plt.Rectangle((.07,.535-k*.044-.017),.86,.042,color='#e8f3f2',zorder=-1))
        row(.55-k*.044,[f'{s:.7f}']+['Expands' if y else 'Falls back' for y in rr],xs,
            [ink]+[teal if y else ochre for y in rr],True)
    line(.339)
    txt(.08,.32,'“Expands” means the shell was expanding and passed the earlier radiation and size tests\n5,000 model time units after conversion. “Falls back” refers to the field’s first climb.',9.1,muted)
    txt(.08,.26,'Why the highlighted row splits',13,ink,True)
    txt(.08,.223,'Pulse 0 leaves enough energy in the moving field to pay the remaining cost of\nclimbing and slowing down. Pulse 1 already has too little to get to the top.\nAn energy bound confirms the split for both calculated starting ranges.',10.5)
    txt(.08,.137,'The switch is an assumption. A particle model still has to explain the current,\nthe conversion into heat and its timing. These runs give no odds for HDblast.',10,teal,True)
    pdf.savefig(fig);plt.close(fig)

    page(3)
    txt(.08,.893,'Could the waves pay for particles?',22,ink,True)
    txt(.08,.836,'Creating particles costs energy. We asked whether the assumed current\ncould supply even the rest energy of an electron-like particle and its\nantiparticle under one proposed production law.',11.7)
    txt(.08,.720,'Test 1    Energy available at the first wave threshold',13,ink,True)
    txt(.08,.681,'Current coefficient in model units    /    higher means more energy removed at fixed field',9,muted)
    ax=fig.add_axes([.08,.545,.84,.105])
    ax.axis('off')
    ax.set(xlim=(0,910000),ylim=(-.55,1.55))
    ax.barh([1,0],[400000,695000],height=.68,color=[ink,ochre])
    for y,center,label in [(1,400000,'Largest tested'),(0,695000,'Minimum required exceeds')]:
        ax.text(14500,y,label,va='center',color='white',size=9.7,weight='bold')
        ax.text(center+13500,y,f'{center:,}',va='center',color=ink,size=11,weight='bold')
    txt(.08,.522,'All 30 runs pass the wave density of 10⁻²⁵. At that first crossing, the assumed\ncurrent already falls short. This rules out using those currents to pay for that\nspecific pair source without another energy supply.',10.7)
    line(.438)
    txt(.08,.414,'Test 2    Let an assumed medium respond gradually',13,ink,True)
    txt(.08,.374,'At fixed steady strength 320,000, we changed only the response time.\nBoth pulses gave the same result at each setting.',10.7)
    xs=[.08,.345]
    response=json.loads((HERE/'response.json').read_text())['runs']
    for i,(q,label) in enumerate(zip((.1,1.,5.),('Shortest','10 times longer','50 times longer'))):
        trials=[z for z in response if z['n']==8192 and z['nu']==320000 and z['q']==q]
        results=[('Crest reached' if z['outcome']=='crest' else
                  'Reversal before comparison' if z['arrival']=='reverse' else
                  'Reversal after comparison') for z in trials]
        assert len(trials)==2 and len(set(results))==1
        row(.305-i*.036,[label,results[0]],xs,[muted,teal if i==0 else ochre],True)
    line(.20)
    txt(.08,.184,'What if the current adjusts to pay for pairs?',12,ink,True)
    txt(.08,.154,'For long waves through harmonic 3, the waves and their products together stay\nbelow one part in 125 million of our smaller target during arrival. This limit assumes\nslowly varying fields, full creation costs and bounds on the shell’s motion. Other\nparticle sources remain open. Neither test shows that a hot gas formed.',9.25,teal,True)
    pdf.savefig(fig);plt.close(fig)
