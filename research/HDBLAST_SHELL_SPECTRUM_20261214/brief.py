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
c.setTitle('HDblast | Does the bounce last long enough?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25199545','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25199545',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
from math import expm1
cases=[r for r in rows('turns.csv') if r['refinement']=='2' and r['outcome']=='recollapse']
assert len(cases)==2
hot=next(r for r in rows('thermal.csv') if r['abs_OmegaK']=='0.01' and r['T_GeV']=='0.01')
base(1)
txt(47,96,'Does the bounce last long enough?','Head',27)
para(129,'A higher-dimensional pulse can briefly reverse a contracting shell in this model. Can the outward motion last long enough to produce a hot, expanding universe?',sz=12,step=18)
line(47,171,565,171)
txt(47,198,'02 / 08','Bold',22,teal)
txt(225,198,'0.213%','Bold',22,rust)
txt(397,198,'5 billion ×','Bold',22,ink)
for x,s in [(47,'histories bounce'),(225,'upper limit on growth'),(397,'minimum factor required')]:
    txt(x,218,s,'Body',9.6,note)
line(47,237,565,237)
txt(47,270,'When the radius starts shrinking again','Head',17)
para(294,'We tested two pulses at four reflection amplitudes each with scalar parameter m = 0.08. Only −0.30 gives a bounce. Both shells then contract again.')
txt(47,350,'Time since contact, in model units','Bold',10,teal)
def X(t):
    return 134+(float(t)-5)*70
for i in range(5,12):
    line(X(i),371,X(i),456)
    txt(X(i)-4,473,str(i),sz=9,color=note)
for row,r in enumerate(cases):
    y=391+row*43
    txt(47,y+3,'Pulse '+str(row),'Bold',10)
    line(134,y,554,y,faint,2)
    line(X(r['up_max']),y,X(r['down_min']),y,teal,10)
    for event in ['up','down']:
        line(X(r[event+'_min']),y,X(r[event+'_max']),y,rust,10)
for x,color,label in [(47,teal,'Expansion'),(196,rust,'Turn occurs in this interval'),(422,faint,'Contraction')]:
    line(x,499,x+21,499,color,7)
    txt(x+29,502,label,sz=9.5,color=note)
growth=[100*expm1(float(r['growth_max'])) for r in cases]
assert growth[0]<.0286 and growth[1]<.213
para(535,'The radius grows by less than 0.0286% for pulse 0 and 0.213% for pulse 1. The colored intervals enclose numerical uncertainty for the specified inputs. They carry no probability of occurrence in nature.')
txt(47,610,'Why waiting longer cannot fix this case','Head',17)
para(635,'Each history reaches a contracting state where the bulk mass term alone exceeds the curvature term. As the radius shrinks, that excess grows. With nonnegative energy, the same equations and no renewed incident wave, the expansion rate cannot pass through zero again.')
txt(47,718,'Scope   /   Reduced shell model, fixed input histories and reflection law','Bold',9,teal)
c.showPage()
base(2)
txt(47,96,'How much expansion is missing?','Head',26)
para(127,'Assume the complete spherical shell becomes our spatial universe. A 10 MeV radiation bath with conserved thermal entropy thereafter fixes its radius at that epoch. The gravity equation then places a lower limit on the growth from the bounce.')
txt(47,202,'Radius growth measured in e-folds','Bold',11,teal)
txt(565,202,'One e-fold multiplies the radius by 2.718…',sz=9,color=note,align='right')
for i,(label,n,color) in enumerate([('Pulse 0',float(cases[0]['growth_max']),rust),('Pulse 1',float(cases[1]['growth_max']),rust),('10 MeV minimum',float(hot['min_N']),teal)]):
    y=236+i*32
    txt(47,y+3,label,'Bold',10)
    line(168,y,469,y,faint,1)
    end=168+n*13.3
    line(168,y,end,y,color,5)
    line(end,y-6,end,y+6,color,2)
    value=('< 0.000285','< 0.002120','≈ 22.334')[i]
    txt(565,y+3,value,'Bold',10,color,'right')
para(331,'Both upper limits are too small to resolve on this scale. The benchmark uses a present Hubble rate of 70 km/s/Mpc and curvature magnitude 0.01. Smaller curvature increases the growth requirement.',sz=10)
line(47,380,565,380)
txt(47,409,'What could change the outcome?','Head',17)
para(435,'With a shallower scalar potential, the same pulses produce about 42.5 e-folds. Adding a transfer of energy from the field to radiation gives 44.2 e-folds and a radiation-dominated phase. If the fluid thermalizes and the bulk length is 10 nm, the shell passes the size test at a temperature near 1.53 TeV.')
para(511,'The transfer law is assumed. The simplest cold vacuum estimate of primordial fluctuations is far too small. A coupled calculation with the radiation is still needed.')
txt(47,572,'Where would the waves appear?','Head',17)
para(598,'Two solvers agree that 99% of the calculated power in the gradual example lies at spatial indices up to 1,716 within the simulated band. If a new expansion phase preserves those labels, that index maps to about 6.2 × 10⁻¹⁷ Hz. One nanohertz would require an index above 27 billion. No wave has been detected in this study.')
txt(47,698,'Explore the spectrum and the assumptions behind the conversion →','Bold',10,teal)
c.linkURL('https://maldonado-research.github.io/HDblast/shell-spectrum/',(47,87,544,111))
txt(47,721,'AI-assisted theoretical research    /    No external peer review','Body',9,note)
c.showPage()
c.save()
