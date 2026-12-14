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
c.setTitle('HDblast | Can a detector miss an overtake?')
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
    txt(47,759,'Research note    /    doi.org/10.5281/zenodo.25180533','Body',9,teal)
    c.linkURL('https://doi.org/10.5281/zenodo.25180533',(47,24,355,44))
    txt(565,759,'MODEL STUDY      %d / 2'%pg,'Bold',9,ink,'right')
def rows(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))

base(1)
txt(47,91,'Can a detector miss an overtake?','Head',26)
end=para(122,'Launch two waves along the same arc. The later pulse starts farther ahead. In this five-dimensional model the earlier front passes it between two observations. A detector that waits for the signal to reach a chosen strength still places the later pulse ahead both times.')
assert end<=190
txt(47,206,'Which pulse leads?','Bold',13,teal)
txt(47,227,'Negative gaps put the later pulse ahead. Positive gaps put the earlier pulse ahead.','Body',10,note)
sample=[r for r in rows('detector.csv') if r['case']=='0-16384' and float(r['R'])==-.3 and r['M']=='1920'
        and r['p']=='12' and float(r['level'])==1.e-5 and float(r['half_width'])==0]
assert len(sample)==2
for i,(key,label,scale,limit) in enumerate([('geometric_gap','Geometric front   /   nanoradians',1e9,4),('gap','Detector at level 10⁻⁵   /   microradians',1e6,500)]):
    y=266+132*i
    txt(47,y,label,'Bold',11)
    line(354,y+14,354,y+92,ink,.65)
    for j,row in enumerate(sample):
        x=float(row[key])*scale
        top=y+35+36*j
        color=teal if x>0 else rust
        txt(47,top+4,'Clock '+row['clock'],'Body',10,note)
        end=354+147*x/limit
        line(354,top,end,top,color,11)
        txt(end+(6 if x>0 else -6),top+3,('%+.3f'%x).replace('-','−'),'Bold',9,color,'left' if x>0 else 'right')
    txt(354,y+104,'0','Body',8,note,'right')
line(47,518,565,518)
end=para(540,'Read the scales separately. One microradian equals 1,000 nanoradians. The upper plot uses the fastest allowed paths. The lower plot uses the numerical wave magnitude. The wave grid cannot directly resolve the geometric lead.',sz=10.2)
assert end<608
txt(47,620,'All 144 threshold comparisons missed the reversal.','Bold',12.2,teal)
end=para(643,'We varied the background, the source shape, the grid, the aperture and the threshold. These are repeated numerical tests. The chart shows one gradual source with a point detector on history 0, reflection amplitude −0.3 and 1,920 time steps.',sz=10.1)
assert end<712
txt(47,721,'Explore the detector online  →','Bold',9.6,teal)
c.linkURL('https://maldonado-research.github.io/HDblast/front-detection/',(47,66,250,87))
c.showPage()
base(2)
txt(47,91,'How faint is the first signal?','Head',26)
end=para(121,'A point near the leading edge can receive a contribution from only a thin part of the source, very early in the launch. We used this restriction and a wave energy estimate to bound the magnitude within the first nanoradian of the geometric front.')
assert end<=187
txt(47,198,'Source','Bold',10,teal)
txt(219,198,'Onset power','Bold',10,teal)
txt(564,198,'Upper bound at unit squared stress','Bold',10,teal,'right')
line(47,209,565,209)
for k,(title,power,limit) in enumerate([('Gradual','16.5','6.2844 × 10⁻¹⁰²'),('Sharper','6.5','9.3870 × 10⁻³⁷')]):
    y=230+29*k
    txt(47,y,title)
    txt(219,y,power)
    txt(564,y,limit,'Bold',11,ink,'right')
    line(47,y+9,565,y+9)
end=para(290,'The bounds hold at the four travel times under the stated background assumptions and quiet initial conditions. The onset powers describe a local expansion that also requires a regular first ray. No conversion to an astronomical strain is assumed.',sz=10)
assert end<358
txt(47,374,'Can the rest of the pulse tell us more?','Bold',13,teal)
end=para(398,'We supplied two choices to a filter, the simulated pair of pulses and a copy displaced by a known amount. The filter removes five patterns caused by grid changes. A pass requires correct identification of both choices.',sz=10.3)
assert end<466
for j,(name,table) in enumerate([('Development grids','filter_scores'),('Additional grids and reflections','additional'),('Different wave solver','spectral')]):
    selected=[r for r in rows(table+'.csv') if r['removed']=='5' and r.get('shared','1')=='1' and
              (r.get('fixed','0')=='0' or r['clock']=='0.096')]
    total=len(selected)
    good=sum(int(r['both_correct']) for r in selected)
    assert (good,total)==[(48,48),(16,16),(15,48)][j]
    y=480+30*j
    color=teal if j!=2 else rust
    txt(47,y,name,'Body',10)
    line(260,y-3,472,y-3,faint,9)
    line(260,y-3,260+212*good/total,y-3,color,9)
    txt(565,y,f'{good} of {total}','Bold',10.5,color,'right')
end=para(575,'All early comparisons failed with the second solver. The filter relies on known geometry and artificially shifted profiles. It cannot yet establish the position of an unknown front. Even a perfect fit would need a separate check of the source positions.',sz=10.3)
assert end<642
line(47,650,565,650)
end=para(672,'This model has no observational detection or established connection to the hot Big Bang. AI-assisted research with internal numerical checks and no independent peer review.',sz=9.6,step=14)
assert end<714
txt(47,721,'Read the assumptions, derivations and numerical tests  →','Bold',9.6,teal)
c.linkURL('https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_FRONT_DETECTION_20261214',(47,66,410,87))
c.showPage()
c.save()
