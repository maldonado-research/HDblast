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
c.setTitle('HDblast | Can the first decay products fit?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25224331','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25224331',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))
def sub(y,title):
    txt(47,y,title,'Bold',13)
def link(x,y,label,suffix):
    txt(x,y,label,'Bold',10,teal)
    c.linkURL('https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_PLASMA_20261215/'+suffix,(x,792-y-3,x+pdfmetrics.stringWidth(label,'Bold',10),792-y+11))
base(1)
txt(47,92,'Can the first decay products fit?', 'Head',25)
para(123,'HDblast asks whether a higher-dimensional event could have started the hot Big Bang. In one proposed sequence, an oscillating field produces heavy particles. Each decays into one lepton and one Higgs particle. How many leptons can the available energy support?',sz=11,step=16.4)
sub(209,'Three of four histories fall short')
para(234,'Identical leptons cannot occupy the same quantum state. To give them the best chance, fill the lowest energy states first and let them use all the energy of both products. Even then, three earlier decay histories cannot keep every lepton they produce.')
tbl=[r for r in rows('threshold.csv') if r['channel']=='vacuum']
txt(47,316,'How much of the emitted lepton count could remain?', 'Bold',11)
txt(47,339,'Decay rate', 'Body',9,note)
txt(152,339,'Allowed share at the final energy', 'Body',9,note)
txt(560,339,'Minimum reduction','Body',9,note,'right')
for i,row in enumerate(tbl):
    y=362+33*i
    f=float(row['min_pair_loss_pauli'])
    txt(50,y+4,['10⁻¹⁰','10⁻⁸','10⁻⁶','10⁻⁴'][i],'Bold',11)
    line(152,y,424,y,faint,12)
    line(152,y,152+272*(1-f),y,teal,12)
    txt(560,y+4,f'{100*f:.1f}%', 'Bold',11,rust if f else teal,'right')
para(491,'The rate is the heavy particle’s rest width divided by its mass. The bars test full conversion at the final comoving energies of four one-way calculations. The slowest passes this overall test but still overfills some low-momentum states if the products stream freely.',sz=9.6,step=14.3)
line(47,548,565,548)
sub(580,'How could the gas escape this limit?')
para(607,'A longer-lived heavy population can raise the energy available at a later time. Other reactions could change the particle count. Simply reshuffling lepton momenta at fixed count and energy cannot repair a failed test.')
para(669,'In a restricted model with empty incoming production states and conserved counts, the universe must expand by a factor greater than 1,000 before 99% of the nonhidden energy can be visible. Returning particles could invalidate this timing bound.',sz=10,step=14.5)
c.showPage()
base(2)
txt(47,90,'The first crowded modes', 'Head',24)
para(123,'We also allowed the decay products to recombine. In this model, one low-momentum Higgs mode reaches a mean occupation of one when less than seven parts in ten trillion of the available energy have become visible. The Bose factor at that momentum doubles.',sz=10.8,step=16)
sub(203,'A large change at one momentum has little initial effect')
para(228,'A parent decays into many possible directions. Averaged over those directions, the change in the collision term stays below 0.63% of the empty-state rate for every parent that crossed the production shell, up to the first unit occupation.')
tab=[r for r in rows('onset.csv') if float(r['threshold'])==1 and float(r['loss_coeff'])==0]
for x,a in [(47,'Decay rate'),(158,'First unit occupation in ln a'),(391,'Free phase by then')]:
    txt(x,306,a,'Bold',10,teal)
for i,row in enumerate(tab):
    y=334+28*i
    line(47,y-17,565,y-17)
    txt(47,y,['10⁻¹⁰','10⁻⁸','10⁻⁶','10⁻⁴'][i],'Body',10)
    txt(158,y,row['early']+'  –  '+row['deadline'],'Body',10)
    txt(391,y,['< 2.528 rad','< 0.113 rad','< 0.01043 rad','< 0.001043 rad'][i],'Body',10)
line(47,429,565,429)
para(450,'The scale factor a starts at one in the imposed empty state. Phase is counted from that start. One full oscillation is 6.28 radians. All four estimates are shorter than a cycle.',sz=9.5,step=14)
sub(509,'Where the approximation needs testing')
para(534,'A separate test compares two models of spontaneous decay. When the fastest on-shell model reaches unit occupation, the finite-duration model gives less than 0.000264 throughout the original momentum band. Softer modes and repeated interactions remain open. The energy test on page 1 is independent of this comparison.',sz=10.4,step=15)
para(616,'The tests assume independent parent populations and free, massless daughters between reactions. A real plasma needs interactions that redistribute energy and change particle numbers. These model results cannot establish a higher-dimensional origin.',sz=10.3,step=15)
link(47,694,'Study and code','README.md')
link(176,694,'Lepton bound','bound.md')
link(294,694,'First modes','onset.md')
link(407,694,'Finite duration','duration.md')
txt(47,721,'AI-assisted theoretical study   •   No external peer review', 'Body',9,note)
c.showPage()
c.save()
