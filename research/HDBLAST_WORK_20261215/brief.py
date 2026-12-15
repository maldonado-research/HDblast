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
c.setTitle('HDblast | Who pays for a rapid decay?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25228049','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25228049',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
def sub(y,title):
    txt(47,y,title,'Bold',13)
def link(x,y,label,suffix):
    txt(x,y,label,'Bold',10,teal)
    c.linkURL('https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_WORK_20261215/'+suffix,(x,792-y-3,x+pdfmetrics.stringWidth(label,'Bold',10),792-y+11))
base(1)
txt(47,92,'Who pays for a rapid decay?','Head',26)
para(127,'HDblast asks whether a higher-dimensional event could start a hot Big Bang. One possible sequence produces heavy particles that decay into leptons and scalars. In an earlier model with a short pulse, the products came out with extra energy. Where did it come from?',sz=11,step=16.4)
sub(225,'Let the source move')
para(251,'A moving quantum system carries the parent through a region where it can convert into two particles. If the pair gains energy, the moving system slows down. If the pair gives energy back, the system speeds up. Energy is conserved in both directions.')
txt(47,327,'Change in pair energy compared with the original parent','Bold',11)
txt(47,350,'First approximation, in parts per million of the parent energy per conversion','Body',9.6,note)
tbl=[r for r in rows('clock.csv') if float(r['speed'])>.9 and float(r['K_gap'])==.42 and int(float(r['dL'])) in (8,16)]
assert len(tbl)==2
for i,r in enumerate(tbl):
    y=388+42*i
    shift=1e6*(float(r['ratio'])-1)
    txt(47,y+4,['Shorter region','Twice as long'][i],'Bold',10.6)
    end=255+shift*43
    line(255,y,end,y,teal if shift>0 else rust,15)
    txt(552,y+4,f'{shift:+.2f}'.replace('-','−'),'Bold',12,teal if shift>0 else rust,'right')
line(255,366,255,447,ink,1)
txt(255,461,'0','Body',9,note,'right')
para(493,'Only the length changes. The first calculation estimates the size of the effect. A separate bound on the error from repeated transitions confirms the direction in both cases.')
sub(572,'A rate alone cannot determine the energy transfer')
para(600,'In a second model, particles interact at a single point. We can tune two versions to convert half the incoming parents. In one the source supplies energy. In the other it receives energy. This exact comparison depends on the specified interaction and cutoff.')
para(675,'Both tests use a static background and an illustrative source. They cannot tell us how much energy a real cosmological event would supply.',sz=9.9)
link(47,720,'Scattering model','clock.md')
link(226,720,'Error check','certificate.py')
link(386,720,'Results table','clock.csv')
c.showPage()
base(2)
txt(47,90,'What happens during expansion?','Head',24)
para(125,'Now prescribe the interaction as a pulse in an expanding universe. The mechanism that delivers the pulse is external. One time scale sets how fast it rises and falls. The youngest particles can experience both parts of the pulse at once.',sz=11,step=16.4)
sub(217,'Almost the same ratio, very different particle counts')
para(244,'We tested two pulse durations at the shortest observation time. The clock is the proper time of an observer moving with the expansion. We compare the energy of each pair with what its parent would carry at the same time.')
txt(47,328,'Rise time','Body',9,note)
txt(340,328,'Pairs per incoming parent¹','Body',9,note,'right')
txt(560,328,'Mean excess per pair','Body',9,note,'right')
tbl=[r for r in rows('ensemble.csv') if r['clock']=='proper' and float(r['T'])==.000252628]
assert len(tbl)==2
for j,r in enumerate(tbl):
    y=359+38*j
    line(47,y-20,565,y-20)
    txt(47,y,f"{int(r['tau']):,}",'Bold',11)
    mant,expo=f"{float(r['N']):.2e}".split('e')
    txt(340,y,mant+' × 10'+str(int(expo)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹')),'Bold',12,teal,'right')
    txt(560,y,f"{(float(r['ratio'])-1)*100:.1f}%",'Bold',12,rust,'right')
para(428,'¹ The table divides each pair count by the same width-to-mass ratio. Multiply by 10⁻⁴ for the leading count in this example. Time is in inverse field-mass units.',sz=9.3,step=13.4)
para(485,'The two counts differ by a factor of about 4.5 × 10¹⁸. A large percentage by itself is a poor indicator of heating. Tiny yields also make the result especially sensitive to omitted reactions.')
sub(566,'What the tests leave open')
para(594,'A short pulse can supply energy directly. Some estimates also depend on how many high-frequency modes are included. We need a physical source whose energy can be tracked during expansion, followed by a test of how the products scatter and share that energy.')
para(670,'These theoretical examples supply no measurement of a plasma temperature or evidence for a higher-dimensional cause of the Big Bang.',sz=9.9)
link(47,720,'Expanding model','ensemble.md')
link(225,720,'Pulse duration','ramps.md')
link(388,720,'Study and references','README.md')
c.showPage()
c.save()
