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
c.setTitle('HDblast | Does the earlier wave gain ground?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25177468','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25177468',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 3'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))

base(1)
txt(47,91,'Does the earlier wave gain ground?','Head',25)
end=para(122,'Launch two pulses at different times. Mark the position of each outward wavefront at two later times. If both fronts travel along a uniform shell at a speed shared at each instant, they cover the same angle between observations. That holds even if the speed changes.')
assert end<=182
txt(47,202,'The five-dimensional model predicts a positive difference.','Bold',12.2,teal)
para(224,'In the model, a pulse can leave the shell, travel through the surrounding space and return. The earlier pulse covers a slightly larger angle during the same observation interval.')
txt(47,285,'Angular advance of the earlier pulse minus that of the later pulse','Bold',11)
txt(47,303,'Computed intervals in nanoradians    •    two incident histories for each internal boundary','Body',9.5,note)
data=rows('front_bounds.csv')
classes=['Fixed end','Negative reflection','Matched','Positive reflection','Free end']
def ix(r):
    v=float(r['R_min'])
    return 0 if v==-1 else 1 if v<0 else 2 if v==0 else 3 if v<1 else 4
def axis(v):return 202+19*v
for v in range(0,19,3):
    line(axis(v),325,axis(v),500,ink if v==0 else faint,.9 if v==0 else .6)
    txt(axis(v)-3,516,str(v),'Body',9,note)
for k,name in enumerate(classes):
    y=343+34*k
    txt(47,y+3,name,'Body',10)
    for j in [0,1]:
        sel=[r for r in data if ix(r)==k and int(r['case'][0])==j]
        lo=min(int(r['minimum']) for r in sel)/1e6
        hi=max(int(r['maximum']) for r in sel)/1e6
        v=y+5-10*j
        line(axis(lo),v,axis(hi),v,[rust,teal][j],6)
for j,x in [(1,47),(0,159)]:
    line(x,538,x+22,538,[rust,teal][j],5)
    txt(x+30,541,'History '+str(j),'Body',9.5,note)
txt(562,541,'Vertical line at 0    /    shared shell speed','Body',9,note,'right')
txt(47,580,'What the comparison cancels','Bold',11.3,teal)
end=para(601,'Each pulse can start from a different patch size. Its radius drops out when we subtract its two positions. A common angular offset at each observation drops out as well. The test assumes a fixed patch for each launch, synchronized observations and identifiable fronts.',sz=10.1,step=14)
assert end<=659
txt(47,675,'The predicted range is 1.89 to 17.72 nanoradians.','Bold',11.5)
para(696,'These bounds pool 56 model combinations, including repeated numerical refinements. The intervals are conditional on the archived inputs. Other propagation laws can also give a positive result.',sz=9.6,step=13)
c.showPage()
base(2)
txt(47,92,'Can we see the first arrival?','Head',26)
end=para(124,'The calculation predicts when a signal could first arrive. It also explains why the edge is so hard to see. For the smooth patch used here, the leading signal grows as the time since onset raised to the power 16.5. Halving that lag cuts the leading term by a factor of about 93,000.')
assert end<=188
txt(47,209,'A simulated pulse at the far receiver','Bold',12,teal)
txt(47,228,'Magnitude relative to the direct peak    /    history 0, reflection amplitude −0.30','Body',9.5,note)
r=[v for v in rows('traces.csv') if v['receiver']=='far']
def mag(v,t):return hypot(float(v[t+'_plus']),float(v[t+'_cross']))
peak=max(mag(v,'direct') for v in r)
X=lambda j:75+485*(j-1800)/200
Y=lambda v:404-142*v
for v in [0,.5,1]:
    line(X(1800),Y(v),X(2000),Y(v))
    txt(68,Y(v)+3,'%g'%v,'Body',9,note,'right')
for i in [1800,1840,1900,1960,2000]:
    txt(X(i)+11,421,str(i),'Body',9,note,'right')
line(X(1840),252,X(1840),405,note)
txt(X(1840)+7,267,'Shell light time','Body',9,note)
for meth,color,dash in [('direct',teal,[]),('periodic',rust,[4,3])]:
    path=c.beginPath()
    for i in range(1800,2001):
        (path.moveTo if i==1800 else path.lineTo)(X(i),792-Y(mag(r[i],meth)/peak))
    c.setLineWidth(1.6)
    c.setStrokeColor(HexColor(color))
    c.setDash(dash)
    c.drawPath(path)
    c.setDash([])
txt(47,446,'Direct grid','Bold',9.5,teal)
txt(119,446,'Periodic waves (dashed)','Bold',9.5,rust)
txt(565,446,'Shell step    /    2,000 steps in the full run','Body',9,note,'right')
end=para(472,'The methods follow the main pulse closely. The fastest path through the interior leads shell light by less than one thousandth of a time step here. Both arrivals fall at nearly the same position on this plot. Neither curve measures the predicted advantage.',sz=10.2,step=14.5)
assert end<533
txt(47,550,'Two experiments, two different questions','Bold',11.4,teal)
end=para(570,'The four-position test uses launch times 0 and 0.030, then observations at 0.056 and 0.096. A separate test uses one launch and two fixed receivers. In that test the predicted arrival-time differences separate ten model cases even with 5% uncertainty in the patch radius. The smallest gap is only 2.35 × 10⁻¹⁰ in conformal time. The clocks have no calibration in seconds.',sz=10.1,step=14.1)
assert end<644
txt(47,660,'Explore the simulation and read the derivation →','Bold',10.2,teal)
c.linkURL('https://maldonado-research.github.io/HDblast/compact-pulse/',(47,125,420,148))
end=para(688,'The probe is imposed. A spherical background alone produces no linear tensor wave in this model. These are theoretical predictions with no observational detection or established connection to the Big Bang. AI-assisted work with internal checks and no external peer review.',sz=9.5,step=13)
assert end<740

c.showPage()
base(3)
txt(47,92,'Which front is ahead?','Head',26)
end=para(123,'A speed that varies with position can imitate the result on page one. A more demanding test moves the second source forward and compares the order of the two fronts. On a single shared path with a unique local speed at each place and time, fronts cannot pass each other.')
assert end<=191
txt(47,211,'The model predicts an overtake in all 56 cases.','Bold',12.1,teal)
end=para(234,'Use the same launch clocks and equal patch radii. Put the second source 0.03000000214 radian ahead of the first. Observe at 0.036 and 0.096. The first observation is earlier than on page one. The table gives the position of the earlier front minus that of the later one.',sz=10.3,step=14.5)
assert end<302
txt(47,321,'Clock','Bold',9.6)
txt(155,321,'Gap in nanoradians','Bold',9.6)
txt(405,321,'Front ahead','Bold',9.6)
data=rows('order.csv')
for i,(key,time,who,col) in enumerate([('first','0.036','Later pulse',rust),('last','0.096','Earlier pulse',teal)]):
    y=354+40*i
    lo=min(int(r[key+'_min']) for r in data)/1e6
    hi=max(int(r[key+'_max']) for r in data)/1e6
    line(47,y-21,565,y-21)
    txt(47,y,time,sz=10.5)
    txt(155,y,('%+.6f  to  %+.6f'%(lo,hi)).replace('-','−'),'Bold',10.5,col)
    txt(405,y,who,'Bold',10.5,col)
line(47,413,565,413)
txt(47,452,'Why the order can change','Bold',11.5,teal)
end=para(475,'The two edges seen on the shell can arrive from different directions in the surrounding space. In this geometry the older front advances faster during the comparison. The calculation predicts exactly one crossing between observations.',sz=10.4,step=15)
assert end<534
txt(47,556,'What would count as evidence?','Bold',11.5,teal)
end=para(579,'The combined error in each gap must stay below 0.543229 nanoradian to guarantee both signs at this placement. The offset was chosen using the modeled histories. An independent test would need precise positions, synchronized clocks and a reliable way to locate each leading edge.',sz=10.3,step=14.5)
assert end<646
txt(47,666,'Read the proof, controls and measurement limits →','Bold',10.2,teal)
c.linkURL('https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_COMPACT_PULSE_20261214/order.md',(47,120,440,141))
end=para(693,'The order test excludes a specific common propagation law if a reversal can be verified. Several modes, transverse paths or a threshold delay could also produce apparent overtaking. This is a prediction of the geometry. The simulated pulse has insufficient resolution to test it.',sz=9.5,step=13)
assert end<739
c.save()
