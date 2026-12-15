"""Build the two-page public summary from the checked tables with ReportLab."""
import csv
from pathlib import Path
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

HERE=Path(__file__).resolve().parent
for key,font in [('Body','DejaVuSans'),('Bold','DejaVuSans-Bold'),('Head','DejaVuSerif')]:
    pdfmetrics.registerFont(TTFont(key,'/usr/share/fonts/truetype/dejavu/'+font+'.ttf'))
c=canvas.Canvas(str(HERE/'brief.pdf'),pagesize=(612,792),invariant=1)
c.setTitle('HDblast | How much energy can go to hidden radiation?')
c.setAuthor('Ricardo Maldonado')
ink='#152F3D'
teal='#036E65'
rust='#AD4D20'
note='#3F5661'
faint='#CBDAD8'
def txt(x,y,s,font='Body',sz=10,color=ink,align='left'):
    c.setFillColor(HexColor(color))
    c.setFont(font,sz)
    width=pdfmetrics.stringWidth(s,font,sz)
    assert width<=526 and (x+width<=576 if align=='left' else x-width>=35),s
    (c.drawString if align=='left' else c.drawRightString)(x,792-y,s)
def para(y,s,width=512,sz=10.6,step=15.7,x=47):
    for line in simpleSplit(s,'Body',sz,width):
        txt(x,y,line,sz=sz,color=note)
        y+=step
    return y
def line(x,y,x1,y1,color=faint,w=.7):
    c.setLineWidth(w)
    c.setStrokeColor(HexColor(color))
    c.line(x,792-y,x1,792-y1)
def base(pg):
    txt(47,38,'HDBLAST    /    EARLY UNIVERSE','Bold',9,teal)
    txt(565,38,'Ricardo Maldonado    •    15 December 2026','Body',9,note,'right')
    line(47,50,565,50)
    line(47,739,565,739)
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25218502','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25218502',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
base(1)
txt(47,89,'How much heat can go to hidden radiation?', 'Head',21)
para(122,'In the HDblast model, a higher-dimensional pulse sets a scalar field in motion. The field heats a charged fluid as the universe expands. Can it then heat ordinary particles while leaving little extra radiation behind?')
txt(47,196,'How much the decay fraction changes the result','Bold',12)
para(222,'Take the 40 histories with the strongest initial drag. Let the field oscillate and decay at one hundredth of its mass in natural units. If every decay heats only the visible sector, all 40 reach a trial target of 0.10 extra neutrino units. The hidden fluid retains all its charge.')
line(47,279,565,279)
txt(47,308,'Returning part of the decay energy to hidden particles','Bold',12)
txt(47,331,'Each line spans the 40 calculated histories. Lower values mean less hidden radiation.',sz=10,color=note)
strong=[r for r in rows('constant.csv') if float(r['drag'])==.3 and float(r['rate'])==.01]
assert len(strong)==40
xp=lambda d:150+322*(d-.075)/.05
for d in [.08,.09,.10,.11,.12]:
    line(xp(d),379,xp(d),552,rust if d==.1 else faint,1.2 if d==.1 else .5)
    txt(xp(d)+11,572,f'{d:.2f}',sz=9,align='right',color=rust if d==.1 else note)
txt(47,369,'Hidden share','Bold',9)
txt(xp(.10)-32,369,'Trial target','Bold',9,rust)
txt(565,369,'At or below 0.10','Bold',9,align='right')
for i,m in enumerate([0,1,3,5,10]):
    y=396+36*i
    txt(47,y+3,f'{m/10:.2f}%','Bold',10)
    val=[float(r['delta' if not m else f'delta_{m:03}']) for r in strong]
    low,high=min(val),max(val)
    if low<.1:
        line(xp(low),y,xp(min(.1,high)),y,teal,7)
    if high>.1:
        line(xp(max(.1,low)),y,xp(high),y,rust,7)
    txt(565,y+3,str(sum(v<=.10 for v in val))+' of 40','Bold',10,ink,'right')
txt(215,594,'Extra radiation in neutrino units',sz=10,color=note)
line(47,612,565,612)
para(639,'The most restrictive history permits about 0.377% of the decay energy to enter the hidden fluid. A slower decay dilutes old radiation, but a persistent return of energy sets a floor. The 0.10 target is an illustrative test. The 40 examples are related model choices, so their counts give no probability of success in nature.')
txt(47,718,'Explore the two experiments at maldonado-research.github.io/HDblast/branching/', 'Bold',10,teal)
c.linkURL('https://maldonado-research.github.io/HDblast/branching/',(47,68,552,87))
c.showPage()
base(2)
txt(47,89,'Can the interaction change smoothly?', 'Head',22)
para(122,'At the end of sustained acceleration, the hidden force divided by field velocity is 66 to 75 times the assumed late visible decay rate. We let both hidden heating and charge production fade while visible heating turns on. The transition ends after the field moves a specified fraction of its starting distance to the minimum of its potential.')
txt(47,210,'How many of the 40 histories reach the 0.10 target?', 'Bold',13)
txt(47,235,'The late return is the share of decay energy sent to hidden particles after the transition.',sz=10,color=note)
for x,label in [(47,'Distance'),(181,'No late return'),(359,'0.10% late return'),(565,'Charge increase')]:
    txt(x,266,label,'Bold',9,align='left' if x==47 else 'right')
charged=[r for r in rows('charged.csv') if float(r['drag'])==.3]
for i,p in enumerate([.01,.025,.05,.075,.10,.20]):
    group=[r for r in charged if float(r['parameter'])==p]
    assert len(group)==40
    vals=[100*(float(r['charge_ratio'])-1) for r in group]
    y=293+24*i
    line(47,y-16,565,y-16)
    font='Bold' if i==2 else 'Body'
    color=teal if i==2 else ink
    txt(47,y,f'{p*100:g}%',font,10,color)
    for x,k in [(181,'delta'),(359,'delta_after_001')]:
        txt(x,y,str(sum(float(r[k])<=.1 for r in group)),font,10,color,'right')
    txt(565,y,f'{min(vals):.2f}–{max(vals):.2f}%',font,10,color,'right')
para(446,'At 5% distance the hidden charge grows by about 4.7%. All 40 examples still meet the target with 0.10% late return. The largest common late return is about 0.192%. Two independent numerical formulations agree on selected examples. The fading law is an assumption.')
line(47,506,565,506)
txt(47,534,'The missing step is a physical source of visible heat', 'Bold',13)
para(559,'We tested a simple decay into fermions that acquire mass from the same field. The changing mass closes the channel for much of each oscillation. On the original visible-only trajectories, a bound including every opening allows at most 0.554% of the prescribed transfer for up to 30 species, using the computed total as denominator. A fully analytic estimate gives 2.81%.')
para(641,'This rules out that prescription as a direct explanation of the assumed source on those trajectories. Particle production as the field crosses zero, scattering and the response of the field to the particles could change the result. The calculation does not establish a higher-dimensional cause of the Big Bang.')
txt(47,719,'AI-assisted theoretical work  •  No external peer review or observational fit', 'Bold',9,teal)
c.showPage()
c.save()
