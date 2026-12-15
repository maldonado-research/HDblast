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
c.setTitle('HDblast | Can a hidden bath heat the visible universe?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25216780','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25216780',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
base(1)
txt(47,89,'Can a hidden bath heat the visible universe?', 'Head',21)
para(122,'In HDblast, a pulse can set a field in motion on an expanding shell. If the field slows by heating a hidden fluid, how much expansion follows? A chemical potential in the fluid changes the answer.')
txt(47,196,'Why the force must change','Bold',13)
para(220,'Assume that one interaction supplies both charge and energy. With a force proportional to field velocity, the fluid would lose entropy in a comoving volume just before the field reverses at finite charge. This fails the second law if no other reservoir can accept the entropy.')
para(298,'We tested a force proportional to the difference between field velocity and the chemical drive. The growth rate of log comoving entropy is then three times a square, so it stays nonnegative. Two solvers agree through the first reversal in all 18 examples.')
line(47,363,565,363)
txt(47,392,'Changing the force at the old reference crossing','Bold',13)
txt(47,414,'Remaining accelerated expansion in e-folds, for four initial drag strengths','Body',10,note)
old=[r for r in rows('evolve.csv') if r['thermal']=='0']
new=[r for r in rows('affinity.csv') if r['thermal']=='0']
txt(47,446,'Drag','Bold',9)
for x,color,label in [(170,note,'Original force'),(364,teal,'With chemical drive')]:
    line(x,443,x+21,443,color,6)
    txt(x+30,446,label,'Bold',9,color)
for i,(a,b) in enumerate(zip(old,new,strict=True)):
    y=471+38*i
    assert float(a['g'])==float(b['g'])
    txt(47,y+9,format(float(a['g']),'.2f'),'Bold',10)
    for off,color,v in [(0,note,float(a['remaining_old'])),(13,teal,float(b['remaining']))]:
        end=104+7*v
        line(104,y+off,end,y+off,color,7)
        txt(end+9,y+off+3,f'{v:.2f}','Bold',9,color)
line(47,624,565,624)
txt(47,651,'The reference wavelength moves','Bold',12,rust)
assert para(674,'At the strongest drag, the difference is over 21 e-folds. That changes how an early wavelength maps to the sky today. To find the reference crossing again, we applied the force earlier, starting at the shell matching time. The result appears on page two.')<735
c.showPage()

base(2)
txt(47,90,'A hotter bath leaves more hidden radiation','Head',21)
para(121,'We recalculated when the reference scale of 0.05 per megaparsec crosses the expansion horizon. At the end of acceleration, we let the remaining field convert instantly to visible radiation while the hidden fluid decouples.')
txt(47,195,'Starting the model at the shell match','Bold',13)
for x,label in [(106,'Initial drag'),(255,'E-folds left'),(391,'Temperature / H'),(557,'Extra radiation')]:
    txt(x,224,label,'Bold',9,note,'right')
line(47,233,565,233)
for i,r in enumerate(rows('remap.csv')[:4]):
    y=254+26*i
    assert r['case']=='0-16384' and float(r['stretch'])==1
    for x,key,prec in [(106,'g',2),(255,'remaining',2),(391,'X_pivot',2),(557,'delta_exit',3)]:
        txt(x,y,format(float(r[key]),'.%df'%prec),'Bold',11,teal if x==557 else ink,'right')
    line(47,y+8,565,y+8)
para(363,'The table uses the original first pulse, initial charge parameter 1/3, thermal normalization 1,000 and previously fitted lengths. H is the expansion rate. Extra radiation is expressed in neutrino units. These are model outputs. Comparing them with observations requires a calculation of fluctuations in the charged fluid.',sz=9.7,step=14)
txt(47,449,'Could a different energy split help?','Bold',13)
txt(47,476,'01   Allowing all the energy to be shared','Bold',10,rust)
para(496,'Pool the field and fluid energy at the same instant. Allow any split and no other entropy reservoir. In the last row, entropy still requires at least 0.2205 extra neutrino units. All five examples at drag 0.30 exceed the trial target of 0.20.')
txt(47,562,'02   Changing the timing','Bold',10,teal)
para(582,'In a separate test with the original constant drag, directing new heat to visible particles earlier can reach 0.20. The latest switch is 0.055 to 0.331 e-folds before acceleration ends, depending on drag. A physical process for such a switch remains to be identified.')
line(47,650,565,650)
para(672,'The force and the exit are proposals. The study tests their consequences and leaves the origin of the Big Bang open. AI-assisted research, without external peer review.',sz=9.8,step=14)
txt(47,717,'Explore the radiation test and its assumptions  →','Bold',10,teal)
c.linkURL('https://maldonado-research.github.io/HDblast/thermal-bath/',(46,68,370,90))
c.showPage()
c.save()
