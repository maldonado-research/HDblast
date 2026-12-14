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
c.setTitle('HDblast | Can the pulse explain primordial fluctuations?')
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
    txt(565,38,'Ricardo Maldonado    •    14 December 2026','Body',9,note,'right')
    line(47,50,565,50)
    line(47,739,565,739)
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25215372','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25215372',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))

base(1)
txt(47,91,'Can the pulse explain primordial structure?', 'Head',23)
para(121,'A pulse striking a closed shell can start a period of rapid expansion in a model of the early universe. Could that same model also explain the tiny variations in density from which galaxies grew?',sz=11.4,step=17)
txt(47,200,'01    /    The earlier solution produces too little power','Bold',12,teal)
para(225,'The cosmic microwave background gives a reference curvature power of about 2.1 × 10⁻⁹. For the first pulse at a bulk length of 10 nm, random exchanges of energy between the field and radiation raise the result from a vacuum contribution of 8.64 × 10⁻⁵⁵ to 2.21 × 10⁻⁴³. Starting with thermal fluctuations gives 8.74 × 10⁻⁴³. Even the strongest of 16 comparisons falls short by more than 26 orders of magnitude.')
line(47,319,565,319)
txt(47,350,'02    /    What happens if we fit the amplitude?','Bold',12,teal)
para(375,'We give the field a shallower descent and tune the bulk length to match the measured power at one scale. The fitted length also sets a candidate frequency limit. How much of the original pulse energy lies below that limit?')
txt(47,445,'Share below the trial bulk Planck frequency','Bold',10.5)
txt(565,445,'First input   /   later match','Body',9,note,'right')
data=[r for r in rows('calibration.csv') if r['case']=='0-16384' and r['n']=='7' and float(r['start'])==5]
assert len(data)==8
for j,(t,clr,lab) in enumerate([('0',teal,'Minimal'),('1',rust,'Thermal')]):
    left=192+167*j
    line(left,466,left+15,466,clr,5)
    txt(left+21,469,lab+' initial state',sz=9,color=note)
for i in range(0,101,25):
    x=148+3.86*i
    line(x,485,x,607)
    txt(x+10,623,str(i)+'%',sz=8.6,color=note,align='right')
for i,g in enumerate(sorted(set(float(r['g']) for r in data))):
    y=500+i*31
    txt(47,y+3,'Drag %.2f'%g,sz=9.2)
    for k,clr in enumerate([teal,rust]):
        v=next(float(r['retained']) for r in data if float(r['g'])==g and int(r['thermal'])==k)
        a=y-6+k*12
        line(148,a,148+386*v,a,clr,6)
        txt(153+386*v,a+2.6,'%.2f%%'%(100*v),sz=8.2,color=clr)
para(651,'Less than half falls below the proposed scale in all 48 fits. The calculation retains the entire pulse. A cutoff here is a test assumption. It has no established status for this classical source.',sz=10.2)
txt(47,718,'Next    /    Can a slower pulse preserve the launch?','Bold',9.5,teal)
c.showPage()

base(2)
txt(47,91,'A timing constraint on the launch','Head',24)
para(123,'Lengthening a pulse while conserving its total energy moves power toward lower frequencies. But the field must still climb an energy barrier before the first reflected signal returns.',sz=11.4,step=17)
txt(47,195,'03    /    Holding the response fixed','Bold',12,teal)
para(219,'For both archived pulses, every uniform stretch from 2 to 30 returns more energy early in the climb than the input can spare. That prevents crossing before the first echo. The bound covers the entire interval, including values between simulations.')
txt(47,291,'04    /    Changing the pulse and its receiver together','Bold',12,teal)
para(315,'We also change the field distance to the crest, the coupling and the channel impedance. This preserves the climb exactly in a simplified equation. With gravity and delayed returns restored, six selected cases cross and expand. Each uses a newly fitted bulk length.')
for x,s in zip([47,144,232,350,462],['Stretch','Drag','Input 0','Input 1','Tilt']):
    txt(x,395,s,'Bold',9.4,note)
line(47,406,565,406)
joint=rows('joint.csv')
for i,s in enumerate(['4','6','8']):
    a,b=sorted([r for r in joint if r['stretch']==s],key=lambda r:r['case'])
    for x,t in zip([47,144,232,350,462],[s+'×','%.2f'%float(a['g']),'%.2f%%'%(100*float(a['retained'])),'%.2f%%'%(100*float(b['retained'])),'%.5f'%float(a['ns'])]):
        txt(x,424+23*i,t,'Bold' if x in [232,350] else 'Body',10.4,teal if x in [232,350] else ink)
line(47,481,565,481)
txt(47,499,'Percentages show the share of each incident pulse below the trial frequency.',sz=9,color=note)
txt(47,540,'What remains unexplained','Head',17)
para(566,'At the same drag, two very different durations give nearly the same tilt. The tilt describes how power changes across spatial scales. It is higher here than the microwave-only reference of 0.9682 ± 0.0032. A full comparison with observations remains open.')
para(629,'The model switches to a four-dimensional approximation after the bounce. It assumes how fluctuations begin and how the field heats radiation. Until those assumptions follow from a physical source, these examples cannot establish what started our universe.')
for x,t,url in [(47,'Equations and reproducible data','https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_SCALAR_POWER_20261214'),(282,'Interactive chart','https://maldonado-research.github.io/HDblast/scalar-power/'),(423,'CMB comparison','https://arxiv.org/abs/2512.10613')]:
    txt(x,717,t,'Bold',9.3,teal)
    c.linkURL(url,(x,71,x+pdfmetrics.stringWidth(t,'Bold',9.3),87))
c.showPage()
c.save()
