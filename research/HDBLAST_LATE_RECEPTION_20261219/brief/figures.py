"""Build the figures from the metric equations and the spherical histories."""
import numpy as np
from numpy.polynomial import Chebyshev
import receive
import radial
from draw import begin, end, point, line, curve, dot, label, bold

axis = 'grey,line width=.55pt'
dashed = ',dash pattern=on 4pt off 2.1pt'
guide = 'grey,line width=.65pt,dash pattern=on 2pt off 2pt'
title = r',font=\sffamily\bfseries'
inset = bold+',fill=white,inner sep=2pt'


def fit(data):
    return {k: Chebyshev.fit(data['u'], data[k], len(data[k])-1)
            for k in ('source', 'fraction', 'sample', 'beam', 'redshift', 'Q0',
                      'flux', 'dgeo', 'E4', 'Wplus', 'Wminus', 'tau', 'r')}


def histories():
    n = 49
    early, full, diff = receive.solve(n, end=.75, history=True)
    return fit(early), fit(full), fit(diff)


def root(poly, lo, hi):
    (z,) = [v.real for v in poly.roots() if abs(v.imag) < 1e-8 and lo < v.real < hi]
    assert poly(z-1e-6)*poly(z+1e-6) < 0
    return z


def heading(name, note):
    return (begin + label(0, 0, name, 'marine', 'west', title)
            + label(463, 0, note, 'grey', 'east'))


def ticks(x, y, pairs, text):
    p = ''
    for z, name in pairs:
        p += line(x(z), y, x(z), y+5, axis) + label(x(z), y+16, name)
    return p + label(240, y+35, text, 'marine', 'center', bold)


def sign(early, full):
    p = heading('Emitted and received contrast', r'Full solution   /   $\ell=2$')
    x = lambda v: 36 + v*414/.75
    y = lambda v: 23 + (1.25-v)*75
    a, b = np.linspace(0, receive.RET, 161), np.linspace(receive.RET, .75, 81)
    u = np.r_[a, b]
    for v in (-1, -.5, 0, .5, 1):
        p += line(x(0), y(v), x(.75), y(v), axis if v == 0 else 'mist,line width=.55pt')
        p += label(x(0)-9, y(v), f'${v:g}$', 'grey', 'east')
    p += line(x(0), y(1.25), x(0), y(-1), axis)
    p += line(x(receive.RET), y(1.15), x(receive.RET), y(-1), guide)
    p += label(x(receive.RET), y(1.19), 'First return to source', 'grey','center',inset)
    for key, col, name, level, opt in [
            ('source', 'tide', 'Emitted power', .797, ''),
            ('fraction', 'ember', 'Received flux', -.14, dashed)]:
        p += curve(x(u), y(np.r_[early[key](a),full[key](b)]), col, opt)
        p += label(x(.355), y(level), name, col, 'center', inset)
        p += dot(x(.65), y(full[key](.65)), col)
        p += label(x(.65), y(full[key](.65))+(-15 if key=='source' else 12),
                   rf'${full[key](.65):+.4f}$', col, 'center', inset)
    flip = root(early['fraction'], .1, .3)
    p += dot(x(flip), y(0), 'ember')
    p += label(x(flip)+8, y(0)-12, rf'${flip:.5f}$', 'ember', 'west', inset)
    positions = [0, .1, .2, .3, .4, .5, .6, .65, .75]
    p += ticks(x,y(-1),[(i, f'{i:g}') for i in positions],r'Background emission time $u$')
    return p+end


def waterfall(full):
    p = heading('How the contrast changes in transit', r'Full solution   /   $u=0.65$')
    x = lambda z: 126+(z+.8)*117
    p += line(x(0), 21, x(0), 153, axis)
    total = 0.
    for i,(k,name) in enumerate([('source','Local power'),('sample','Age sampled'),
                               ('beam','Beam area'),('redshift','Frequency shift'),
                               ('fraction','Received flux')]):
        y = 31+i*28
        z = full[k](.65)
        if i==4:
            assert abs(total-z) < 1e-10
            total = 0.
        col = 'marine' if i==4 else ('ember' if z<0 else 'tide')
        p += label(0, y, name, col, 'west', bold)
        p += label(456, y, rf'${z:+.5f}$', col, 'east', bold)
        p += rf'\fill[{col}] {point(x(total),y-7)} rectangle {point(x(total+z),y+7)};'+'\n'
        total += z
        if i<4:
            p += line(x(total), y+7, x(total), y+21, guide)
    for t in [-.5,0,.5,1]:
        p += label(x(t), 165, f'${t:g}$')
    return p+end


def peaks(diff):
    p = heading('When the two changes peak', 'Difference divided by its own maximum')
    x = lambda u: 36 + (u-receive.RET)*410/(.75-receive.RET)
    y = lambda v: 49 + (1-v)*106
    for v in (0,.5,1):
        p += line(x(receive.RET),y(v),x(.75),y(v),axis if v==0 else 'mist,line width=.55pt')
        p += label(x(receive.RET)-9, y(v), f'${v:g}$', 'grey', 'east')
    u = np.linspace(receive.RET,.75,241)
    for key, name, col, opt, side in [('flux','Flux','tide','',-1),
                                      ('dgeo','Density','ember',dashed,1)]:
        z = root(diff[key].deriv(), .61, .70)
        peak = diff[key](z)
        p += line(x(z),y(1),x(z),y(0),guide)
        p += curve(x(u),y(diff[key](u)/peak),col,opt)
        p += dot(x(z),y(1),col)
        p += label(x(z),y(1)-16,rf'{name}   ${z:.5f}$',col,'east' if side==-1 else 'west',bold)
    p += ticks(x, y(0), [(receive.RET,'0.50491'), (.55,'0.55'), (.60,'0.60'),
                          (.65,'0.65'),(.70,'0.70'),(.75,'0.75')],r'Background emission time $u$')
    return p+end
def tide(diff):
    p = heading('The change in intrinsic tidal curvature', r'Contributions $\times 10^{12}$')
    x = lambda u: 36 + (u-.67)*410/.08
    y = lambda v: 26 + (2.5-v)*30
    for v in (2,1,0,-1,-2):
        p += line(x(.67),y(v),x(.75),y(v),axis if v==0 else 'mist,line width=.55pt')
        p += label(x(.67)-9,y(v),f'${v}$','grey','east')
    u = np.linspace(.67,.75,161)
    z = root(diff['E4'], .72,.75)
    total = diff['E4'](u)*1e12
    rays = (diff['Wplus'](u)+diff['Wminus'](u))*1e12/8
    p += line(x(z),y(2.25),x(z),y(-2.25),guide)
    for v, name, height, col, opt in [
            (total-rays,'Mixed term',1.45,'tide',dashed),
            (rays,'Two null terms',-2.23,'ember',',dash pattern=on 1.4pt off 1.4pt'),
            (total,'Sum',-.33,'marine','')]:
        p += curve(x(u),y(v),col,opt)
        p += label(x(.697),y(height),name,col,'center',inset)
    p += dot(x(z),y(0),'marine')
    p += label(x(z)-7,y(0)-12,rf'${z:.5f}$','marine','east',inset)
    p += ticks(x,y(-2.5),[(v,f'{v:.2f}') for v in [.67,.69,.71,.73,.75]],
               r'Background emission time $u$')
    return p+end


def cap():
    p = heading('Fraction of the instantaneous power limit used', r'Spherical case')
    x = lambda u: 48 + (u-.5)*397/.20
    y = lambda v: 25 + (1-v)*66
    p += line(x(.5),y(.5),x(.7),y(.5))
    p += line(x(.5),y(1),x(.7),y(1),'marine,line width=1.35pt,dash pattern=on 4pt off 2pt')
    p += curve([x(i) for i in (.5,.55,.55,.6,.6,.7)],
               [y(i) for i in (1,1,.5,.5,1,1)],'tide')
    for level in (.5,1):
        p += label(x(.5)-8, y(level), f'{level:g}', 'grey', 'east')
    p += label(x(.575), y(.76),'Half power','tide','center',bold)
    p += label(x(.65), y(.76),'Full power resumes','tide','center',bold)
    p += ticks(x, y(.23), [(v,f'{v:.2f}') for v in [.50,.55,.6,.65,.7]],
               r'Emitter proper time $u$')
    return p+end


def comparison():
    out = radial.run(4096)
    rows = ''
    for u in (.575, .65, .70):
        rows += (rf"${out[u,'base age']:.5f}$ & ${u:.3f}$ & ${out[u,'test u']:.6f}$ & "
                 rf"${100*out[u,'fraction flux']:+.4f}\%$ & "
                 rf"${100*out[u,'fraction density']:+.4f}\%$\\"+"\n")
    return rows+r'\bottomrule'+'\n'


def generate(work):
    early, full, diff = histories()
    for name, body in [('sign', sign(early,full)), ('waterfall', waterfall(full)),
                       ('peaks', peaks(diff)), ('tide', tide(diff)),
                       ('cap', cap()), ('comparison', comparison()), ('envelope', envelope())]:
        (work / (name+'.tex')).write_text(body)
def envelope():
    import bounds
    values = bounds.run(2048)
    p = heading('Best instantaneous flux and its cost', 'Relative to continuous full power')
    x = lambda v: 110 + (v-.65)*470
    p += label(0,27,r'Wall age', 'grey','west',bold)
    p += label(x(.788),27,'Density', 'ember','center',bold)
    p += label(x(1.124),27,'Flux', 'tide','center',bold)
    p += line(x(1),22,x(1),212,axis)
    p += label(x(1),15,r'$1$', 'grey','center')
    for i,(u,(flux,density,_,_,age)) in enumerate(values.items()):
        y = 49 + 25*i
        p += label(0, y, 'Limit' if np.isinf(age) else rf'${age:.3f}$', 'marine', 'west', bold)
        p += line(x(density),y,x(flux),y, 'mist,line width=1.25pt')
        for val,col,sgn,anchor in [(density,'ember',-1,'east'),(flux,'tide',1,'west')]:
            p += dot(x(val),y,col)
            p += label(x(val)+sgn*7,y,rf'${val:.4f}$',col,anchor)
    return p+end
