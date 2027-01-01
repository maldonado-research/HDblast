"""Build report.pdf from the saved background and scale checks.

Run with Python 3.12 and Matplotlib 3.10.8 next to or within the study.
"""
import csv
from math import exp, log, sqrt
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
STUDY = ROOT if (ROOT/'fits.csv').is_file() else ROOT/'study'
TITLE = 'What does a quieter start cost?'
SITE = 'https://maldonado-research.github.io/HDblast/coupling/#reservoir'
REPO = 'https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_RESERVOIR_20270101'
INK, GRAY, TEAL, RUST = '#103348', '#47616E', '#00655C', '#AA3D13'
RULE, MINT, PEACH, FAINT = '#C8DAD9', '#E7F4F1', '#FCEDE5', '#F2F6F6'
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42,
                     'text.color': INK, 'axes.labelcolor': INK,
                     'xtick.color': GRAY, 'ytick.color': GRAY})


def put(x, y, label, size=10., color=INK, bold=False, **kwargs):
    return fig.text(x, y, label, va='top', color=color, fontsize=size,
                    weight='bold' if bold else 'normal', linespacing=1.4, **kwargs)


def rule(y, start=.084, end=.916, color=RULE, lw=.8):
    fig.add_artist(Line2D([start, end], [y, y], color=color, lw=lw,
                          transform=fig.transFigure))


def box(x, y, w, h, color):
    fig.add_artist(Rectangle((x, y), w, h, color=color, lw=0,
                             transform=fig.transFigure))


def section(y, label):
    put(.084, y, label, 12.5, TEAL, True)


def page(label, title):
    global fig
    fig = plt.figure(figsize=(8.27, 10.8), dpi=100)
    n = pdf.get_pagecount()+1
    put(.084, .947, 'HDBLAST     /     '+label, 9.5, TEAL, True)
    put(.916, .947, f'1 JANUARY 2027 UTC     /     {n} OF 5', 9.1, GRAY, True, ha='right')
    rule(.914)
    put(.081, .892, title, 19, INK, True)
    rule(.067)
    put(.084, .051, 'Ricardo Maldonado    /    HDblast    /    AI-assisted study', 8.3, GRAY)
    put(.77, .051, 'Study files', 8.3, TEAL, True, url=REPO, ha='right')
    put(.916, .051, 'Interactive', 8.3, TEAL, True, url=SITE, ha='right')


def save():
    fig.canvas.draw()
    boxes = []
    for t in fig.texts:
        b = t.get_window_extent().transformed(fig.transFigure.inverted())
        if b.x0 < .077 or b.x1 > .925 or b.y0 < .015 or b.y1 > .98:
            raise ValueError((t.get_text(), b.bounds))
        for other, label in boxes:
            if b.overlaps(other):
                raise ValueError((t.get_text(), label))
        boxes.append((b, t.get_text()))
    pdf.savefig(fig)
    plt.close(fig)


def axes(pos):
    ax = fig.add_axes(pos)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color=RULE, lw=.7)
    ax.tick_params(length=0, labelsize=8.8, pad=5)
    ax.minorticks_off()
    return ax


def cells(y, values, ends, header=False, emphasis=False, size=9.4):
    for i, (x, text) in enumerate(zip(ends, values, strict=True)):
        put(x, y, text, size, GRAY if header else INK, header or emphasis,
            ha='left' if i == 0 else 'right')


def load(file):
    with (STUDY/file).open(newline='') as stream:
        return list(csv.DictReader(stream))


def link(file):
    return REPO.replace('/tree/', '/blob/') + '/' + file

def references(*links):
    for i,(label,src) in enumerate(links):
        put(.084+.281*i,.101,label+'  ↗',9,TEAL,True,url=link(src))


import numpy as np
import sys
sys.path.insert(0,str(STUDY))
import transfer

def first():
    page('01   /   THE HYPOTHESIS',TITLE)
    put(.084,.828,'Could a higher-dimensional pulse have heated our universe? HDblast models an\n'
                  'incoming wave that pushes a field on an already expanding shell. This study asks\n'
                  'how much the field must fluctuate when it absorbs energy and experiences drag.',10.9)
    section(.725,'A lower limit on field and velocity uncertainty')
    put(.084,.688,'Hold one trial geometry and its target power fixed. Each oscillator frequency can\n'
                  'start with a different correlation with the field. How small can their combined effect\n'
                  'on its motion be? Limiting the energy used to prepare the state raises the minimum.',10)
    rows=load('budget.csv')[::-1]
    x=[float(r['energy_limit']) for r in rows]
    y=[float(r['kinetic_det']) for r in rows]
    ax=axes([.15,.334,.72,.231])
    ax.set_xscale('log')
    ax.plot(x,y,color=TEAL,lw=1.3,marker='o',ms=5.5)
    ax.axhline(4.1908498,color=RUST,linestyle='--',lw=1.3)
    ax.set_xlim(66,13500)
    ax.set_xticks([100,200,500,1000,5000,10000],['100','200','500','1,000','5,000','10,000'])
    ax.set_ylim(0,66)
    ax.set_yticks([0,15,30,45,60])
    ax.set_xlabel('Startup energy cap per real mode   /   logarithmic axis',fontsize=9.2,labelpad=9)
    ax.set_ylabel('Minimum determinant',fontsize=9.2,labelpad=9)
    ax.text(90,7.4,'4.19  /  no energy cap',fontsize=8.5,color=RUST,weight='bold')
    ax.text(135,55,'54.13 at a cap of 100',fontsize=8.7,color=TEAL,weight='bold')
    box(.084,.153,.832,.099,MINT)
    put(.102,.238,'How to read the result',10,TEAL,True)
    put(.102,.21,'The normalized covariance determinant has a quantum minimum of 1. At this\n'
                  'boundary even the best unconstrained shift needs 4.19. Dots are separately\n'
                  'optimized budgets. Lines guide the eye. See page 3 for the proof.',9.4)
    references(('Bound','bound.md'),('Numerical values','budget.csv'),('Study guide','README.md'))
    save()


def second():
    page('02   /   THE MECHANISM','One drag law, different initial motion')
    put(.084,.823,'The model couples a massless test field to two sets of oscillators. The incoming\n'
                  'channel supplies vacuum noise. A second channel supplies warm noise. Both have\n'
                  'a finite response time. Their Hamiltonian is positive at each instant, although the\n'
                  'expansion can do work on them.',10)
    section(.699,'What happens when correlations are switched on?')
    alpha=np.linspace(0.,1.,401)
    s,c,w,vb,shift=transfer.coefficients(.282,.00343,2.,72.,96)
    curves=[(.5*(vb*(1-alpha)**2+shift*alpha**2),RUST,'Startup energy',12000),
            (np.polynomial.polynomial.polyval(alpha,s+c+w),TEAL,'Late variance',5)]
    for i,(y,col,label,top) in enumerate(curves):
        xx=.148+.427*i
        put(xx,.647,label,10,col,True)
        ax=axes([xx,.424,.318,.177])
        ax.plot(alpha,y,color=col,lw=2)
        ax.set_xlim(0,1)
        ax.set_ylim(0,top)
        ax.set_xticks([0,.5,1])
        ax.set_yticks([0,top/2,top])
        ax.set_xlabel('Common shift fraction',fontsize=8.8,labelpad=8)
    put(.084,.337,'At zero shift the field starts independently of the bath. Its velocity then contains\n'
                  'extra noise. At full shift, correlations remove the extra velocity noise and create\n'
                  'a brief force. The two effects are fixed by the same coupling.',10)
    box(.084,.149,.832,.093,FAINT)
    put(.102,.23,'Fixed illustration    /    H = 0.282     τ = 0.00343     X = 2     T/H physical = 72',9.2,GRAY,True)
    put(.102,.201,'The cheapest common shift costs 81.99. Varying shifts by frequency lowers this\n'
                  'to 65.58. Full cancellation costs 11,513.93. One energy unit is half the physical\n'
                  'Hubble rate in natural units. These values apply to one real oscillator.',9.2)
    references(('Model','model.md'),('Preparation cost','cost.md'),('Initial checks','startup.py'))
    save()


def third():
    page('03   /   THE BOUND','Why a better shift cannot beat the limit')
    put(.084,.824,'Use the lowest length allowed by the curvature and launch momentum tests for\n'
                  'response time 0.00343. Start the mode at twice the Hubble rate. At this boundary\n'
                  'the temperature ratio is 44.20 and the target variance is 1.25917.',10.2)
    section(.72,'A global inequality at this one boundary')
    put(.084,.681,'Write w for the unshifted fraction at each frequency. Its squared norm W, weighted\n'
                  'by the free bath variance, is the extra scaled velocity variance. The normalized\n'
                  'determinant is 1 + 0.625 W. The late variance S depends on the whole profile only\n'
                  'through two weighted averages and W.',10)
    box(.084,.488,.832,.066,MINT)
    put(.115,.536,r'$S(w)=S_1+\langle l w\rangle+\beta\langle k w\rangle^2+C_0 W$',13.6,TEAL,True)
    put(.084,.457,'Subtract a positive multiple of W and a nonnegative multiple of energy E from S.\n'
                  'For the budgets shown on page 1, the remaining quadratic is strictly\n'
                  'concave by the weighted Cauchy–Schwarz inequality. A clipped stationary profile\n'
                  'therefore gives its global maximum. For that profile, marked by a star,',10)
    put(.118,.33,r'$S-S_* \leq (\mu+C_0)(W-W_*)+2q(E-E_*).$',12.4,INK,True)
    put(.084,.27,'Reaching the target at or below the energy cap forces W to be at least W*. This\n'
                  'rules out quieter preparations across the specified momentum shifts. Other initial\n'
                  'field states or bath spectra could change the limit. The inequality is analytic.\n'
                  'The reported optima use numerical quadrature and independent checks.',10)
    references(('Mathematics','bound.md'),('Without a cap','bound.py'),('With a cap','budget.py'))
    save()


def fourth():
    page('04   /   SCALE TESTS','Which preparations pass both checks?')
    put(.084,.824,'For each trial, adjust the bulk length to match one reference amplitude. Check the\n'
                  'curvature and the momentum of a short mode at launch. Below, keep the response\n'
                  'time at 0.00343 and start the test mode at twice the expansion rate.',10.2)
    ends=[.095,.498,.657,.778,.902]
    cells(.712,['Preparation','Length¹','1,000 K','χ','Both'],ends,True)
    rule(.68)
    rows=[r for r in load('fits.csv') if r['X']=='2.0' and r['tau']=='0.00343']
    for j,(r,name) in enumerate(zip(rows,['Independent','Cheapest common','Half shift','Full shift'],strict=True)):
        yy=.667-.044*j
        if j==3:
            box(.084,yy-.03,.832,.041,PEACH)
        cells(yy,[name,f"{float(r['ell'])/1e6:.3f}",f"{1000*float(r['K']):.3f}",
                  f"{float(r['chi']):.3f}",'Yes' if int(r['both']) else 'No'],ends,emphasis=(j==3))
    put(.095,.475,'¹ Dimensionless bulk length in millions. The two scale tests require 1,000 K ≤ 1 and χ ≤ 1.',8.6,GRAY)
    section(.407,'A local slope is a further check')
    put(.084,.369,'Across 120 fits, the proxy spectral index ranges from 0.96265 to 0.96373. The\n'
                  'calculation holds the fitted length fixed and varies the wavelength. Running ranges\n'
                  'from −0.000736 to −0.000674. These figures depend on how the initial states of\n'
                  'neighboring modes are related.',10)
    box(.084,.15,.832,.094,FAINT)
    put(.102,.232,'Limits of comparison',9.8,TEAL,True)
    put(.102,.204,'The apparent proximity to the Planck reference index does not establish a fit.\n'
                  'A prediction for microwave background data needs the coupled field, radiation,\n'
                  'metric and bulk perturbations. No observational likelihood was evaluated.',9.4)
    references(('Calibration','scales.md'),('Slope and running','band.md'),('All fits','fits.csv'))
    save()
def fifth():
    page('05   /   LEAKAGE','A fast expansion can hide a cold shell')
    put(.084,.824,'Now use an earlier, separately calibrated history. Open one channel into the extra\n'
                  'dimension for each allowed tangential momentum after acceleration ends. Evolve\n'
                  'the shell, its energy loss and the contribution of the bulk to the expansion until\n'
                  'H reaches 0.01. The initial comparison assumes that no rays return.',10.2)
    section(.696,'What supplies the expansion at the cutoff?')
    put(.084,.65,'Visible radiation term',9.5,TEAL,True)
    put(.48,.65,'Bulk mass term',9.5,RUST,True)
    for j,(lbl,piece,readout) in enumerate([('Closed channel',.999975,'≈100%'),('Limited bandwidth',.399429482,'39.94%'),
                                            ('Open continuum',.00190831,'0.19%')]):
        y=.60-j*.064
        put(.084,y,lbl,9.5,INK,True)
        box(.33,y-.021,.45,.023,RUST)
        box(.33,y-.021,.45*piece,.023,TEAL)
        put(.91,y,readout,9.5,TEAL,True,ha='right')
    put(.084,.413,'Numbers give the visible share. The small quadratic wall term is below 0.003%.\n'
                  'The limited case transmits below a sharp frequency cutoff of 1/τ. At full bandwidth\n'
                  'the crossing time changes by about 0.14 in bulk units, yet the comoving visible\n'
                  'energy falls to about 0.18% of its starting value.',9.6,GRAY)
    section(.286,'Why returning rays matter')
    put(.084,.245,'Rays launched almost parallel to the shell can strike it again. In the weak-emission\n'
                  'planar test, about 0.12% of broadband emitted comoving energy returns by the cut.\n'
                  'This estimate cannot correct a strongly emitting solution. That requires tracking\n'
                  'radiation through the changing bulk and its interaction with the shell on each visit.',9.9)
    references(('Thermal emission','heat.md'),('Gravity','feedback.md'),('First returns','return.md'))
    save()
if __name__=='__main__':
    with PdfPages(STUDY/'report.pdf',metadata={'Title':TITLE,'Author':'Ricardo Maldonado',
                                             'CreationDate':None}) as pdf:
        first()
        second()
        third()
        fourth()
        fifth()
