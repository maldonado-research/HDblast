"""Build the two-page public summary from the checked tables with ReportLab."""
import csv
from math import hypot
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
c.setTitle('HDblast | Can a simulation create a false early signal?')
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
    txt(47,38,'HDBLAST    /    GRAVITATIONAL WAVES','Bold',9,teal)
    txt(565,38,'Ricardo Maldonado    •    14 December 2026','Body',9,note,'right')
    line(47,50,565,50)
    line(47,739,565,739)
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25175926','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25175926',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))

base(1)
txt(47,90,'Can a simulation create','Head',27)
txt(47,123,'a false early signal?','Head',27)
end=para(157,'Yes. In our five-dimensional model, a wave can in principle take a shorter path between two points on a moving shell. But cutting off the angular expansion also spreads a localized source across the shell. That alone makes a distant receiver respond early.')
assert end<=232
txt(47,245,'Far receiver   /   angular degree through 1,024','Bold',13)
txt(47,265,'Each curve is scaled to its own largest sampled amplitude in this window.','Body',10,note)
data=rows('profiles.csv')
x0,x1=77,554
y0,y1=293,461
c.setFillColor(HexColor('#EEF4F2'))
c.rect(x0,792-y1,(x1-x0)/2,y1-y0,fill=1,stroke=0)
for i in range(5):
    y=y1-(y1-y0)*i/4
    line(x0,y,x1,y)
    txt(x0-7,y+3,'%g'%(i*.25),'Body',8.6,note,'right')
    x=x0+(x1-x0)*i/4
    txt(x+6,y1+16,'%d%%'%(25*i),'Body',8.6,note,'right')
for name,color in [('sharp',rust),('smooth',teal)]:
    part=[r for r in data if r['degree']=='1024' and r['receiver']=='far' and r['window']==name]
    assert len(part)==129
    points=[(x0+(x1-x0)*float(r['fraction']),y1-(y1-y0)*hypot(float(r['plus']),float(r['cross']))) for r in part]
    for a,b in zip(points,points[1:]):
        line(*a,*b,color,1.7)
txt(181,497,'Elapsed fraction of shell light travel time','Body',10,note)
txt(47,526,'Abrupt cutoff','Bold',11,rust)
txt(308,526,'Gradual cutoff','Bold',11,teal)
txt(47,556,'100%','Head',22,rust)
txt(308,556,'0.024%','Head',22,teal)
para(578,'Largest amplitude in the shaded first half, relative to the peak through 100%.',235,9.4,13)
para(578,'The smoother weights suppress most of the early response in this example.',241,9.4,13,308)
line(47,616,565,616)
end=para(638,'Both curves use the same source history and geometry with reflection amplitude −0.300. The simulated signal has two polarization components. The graph shows their combined magnitude for input 0 on the 16,384 grid. The geometric lead is too small to see on this axis. Neither curve establishes an early gravitational arrival.',sz=10.2)
assert end<=732
c.showPage()
base(2)
txt(47,97,'What could distinguish a real front?','Head',24)
end=para(135,'Place receivers at 1/47 and 5/47 radians from the source. A gravitational signal that travels through the bulk could reach them slightly before light constrained to the shell. We tested two ways to study that tiny difference.')
assert end<216
txt(47,224,'1    Resolve the wave in angle','Bold',14,teal)
end=para(251,'Suppose a polarization reaches half its maximum at the near receiver and is below 1% at three specified points just past the front. Even in the most favorable family, reconstructing this contrast requires angular degree at least 2,751,444,876. The moving-shell simulation reaches 1,024. The bound applies only to this direct spatial test.')
assert end<354
txt(47,364,'2    Compare polarizations over time','Bold',14,teal)
end=para(391,'For the ideal point source, divide the plus component by the cross component at each receiver. Compare the far ratio to the near one. The deficit D is one million times one minus that quotient. A common term from wave propagation cancels in the initial rate of change.')
assert end<474
txt(47,483,'Input','Bold',9)
txt(193,483,'Reflection','Bold',9,ink,'right')
txt(359,483,'Initial D (ppm)','Bold',9,ink,'right')
txt(565,483,'Initial slope (ppm / time unit)','Bold',9,ink,'right')
for i,row in enumerate(rows('slopes.csv')[1:]):
    top=494+i*23
    line(47,top,565,top)
    txt(47,top+15,row['case'][0])
    txt(193,top+15,'%+.3f'%float(row['R']),'Body',10,note,'right')
    txt(359,top+15,'%.6f'%float(row['D0_ppm']),'Body',10,note,'right')
    txt(565,top+15,f"{float(row['D_slope_ppm']):,.0f}",'Body',10,note,'right')
line(47,586,565,586)
end=para(608,'The slopes use matched delays on the source clock in model units. They describe the limit just after arrival. An actual pulse has finite size, and we have no error bound at a specified delay. The spherical background alone supplies no linear tensor signal.',sz=10.1)
assert end<683
txt(47,692,'Scope','Bold',10,teal)
para(710,'AI-assisted theoretical study with internal checks. No external peer review, observational detection or demonstration of a higher-dimensional origin of the Big Bang.',512,9.5,13)
c.save()
