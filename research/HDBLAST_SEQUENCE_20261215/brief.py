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
c.setTitle('HDblast | Can repeated bursts heat the universe?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25221041','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25221041',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
def sub(y,title):
    txt(47,y,title,'Bold',13)
def link(x,y,label,suffix):
    txt(x,y,label,'Bold',10,teal)
    c.linkURL('https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SEQUENCE_20261215/'+suffix,(x,792-y-3,x+pdfmetrics.stringWidth(label,'Bold',10),792-y+11))
base(1)
txt(47,94,'Can repeated bursts heat the universe?', 'Head',24)
para(126,'HDblast asks whether a higher-dimensional event could have set a field in motion and helped start the hot Big Bang. The field can produce particles each time it crosses its minimum. We followed 64 such bursts in a four-dimensional model.',sz=11,step=16)
sub(204,'Expansion does one job. Heating has to do another.')
para(228,'The hidden radiation left by an earlier interaction dilutes as space expands. The field stores energy for longer. At each crossing we asked how much hidden radiation would remain relative to visible light if we converted the entire nonhidden energy budget into light right then.')
txt(47,302,'Hypothetical excess in equivalent neutrino units','Bold',10,note)
track=rows('cycles.csv')
assert len(track)==840
def y(d):
    return 481-320*d
for value in [0,.1,.2,.3,.4]:
    color=teal if value==.1 else faint
    line(86,y(value),560,y(value),color,1.1 if value==.1 else .5)
    txt(73,y(value)+3,'%.1f'%value,sz=9,color=note,align='right')
txt(98,y(.1)-7,'Trial target','Bold',8.5,teal)
for j,num in enumerate([1,2,4,8,16,32,64]):
    x=113+69*j
    values=[float(r['delta_flash']) for r in track if int(r['cycle'])==num]
    low,high=min(values),max(values)
    assert len(values)==120
    line(x,y(low),x,y(high),ink,4)
    for v in [low,high]:
        c.setFillColor(HexColor(ink))
        c.circle(x,792-y(v),2.7,stroke=0,fill=1)
    txt(x-5,y(0)+17,str(num),sz=9.5)
    txt(x-12,y(high)-(23 if num==64 else 10),'%.3f'%high,'Bold',8.8,ink)
txt(234,518,'Number of completed bursts','Bold',9,note)
para(541,'Each bar spans 40 initial histories at three particle decay rates. Labels show the largest excess. The trial target is a choice for this calculation. The bars show variation across inputs.',sz=9.6,step=14)
line(47,579,565,579)
txt(47,615,'Less than 13 parts per million','Head',20,teal)
end=[r for r in track if int(r['cycle'])==64]
assert max(float(r['visible_fraction']) for r in end)<13.e-6
para(644,'That is how much of the nonhidden energy had actually become visible light after 64 bursts in every run. With stable particles, the visible share stayed exactly zero. In all 120 runs, complete conversion would have met the trial target by the 21st crossing.')
link(47,716,'Burst equations','cycles.md')
link(211,716,'Expansion proof','retention.md')
link(393,716,'Chart data','cycles.csv')
c.showPage()
base(2)
txt(47,94,'What can reverse, and what persists?', 'Head',24)
sub(138,'Particle creation can reverse')
para(164,'We kept the quantum phase in two calculations with stable particles on prescribed expanding backgrounds. The comoving particle count fell in 21 and 25 of 63 intervals. Removing phase information at each turn eliminated every decrease. Returning energy to the field matters.')
probe=[r for r in rows('dirac.csv') if r['stretch']=='1']
assert len(probe)==64
txt(47,226,'Comoving particle count, normalized to the first ideal burst','Bold',9.4,note)
for value in [0,10,20,30]:
    yp=370-4.4*value
    line(77,yp,558,yp,faint,.5)
    txt(66,yp+3,str(value),sz=9,color=note,align='right')
for field,col in [('number_dephased',rust),('number',teal)]:
    points=[(77+481*j/63,370-4.4*float(r[field])) for j,r in enumerate(probe)]
    for (x,v),(x1,v1) in zip(points,points[1:]):
        line(x,v,x1,v1,col,1.6)
for n in [1,16,32,48,64]:
    txt(73+481*(n-1)/63,386,str(n),sz=9)
txt(76,405,'Turn number',sz=8.8,color=note)
txt(214,405,'Phase retained','Bold',9,teal)
txt(372,405,'Phase removed at turns','Bold',9,rust)
para(426,'The faster initial field illustrates the difference. These probes neglect particle feedback.',sz=9.3)
sub(469,'The dilution can persist')
para(494,'We derived an energy inequality that allows particles to give energy back to the field. Under the early production bounds and the later kinetic equations, the hypothetical excess stays below 0.09926 from crossing 37 onward. The stronger condition takes a few more crossings than in the phase-averaged simulations.')
sub(577,'How would the gas heat visible matter?')
para(601,'A late model with limited fermion states eventually drains the field even with occupied incoming states. Across three assumed starting times, converting 98.90% of the final nonhidden radiation into visible matter would suffice for the trial target. The actual interaction is unresolved.')
para(667,'AI-assisted theoretical research without external peer review. The calculations do not establish a higher-dimensional cause of the Big Bang or an observational limit.',sz=9.5,step=14)
link(47,716,'Quantum evolution','dirac.md')
link(221,716,'Occupied states','bridge.md')
link(412,716,'Study and code','README.md')
c.showPage()
c.save()
