"""Recompute the plotted histories and the spectra. Standard library only."""
from math import ceil, expm1, inf, log, log2, pi, sqrt
from typing import NamedTuple
from draw import begin, end, label, line, curve, dot, bold, point


FIRST, OPEN, END = 2.23774287386811, 3.671418026706, 4.671418026706
PLANCK = pi**2/6
E, B = 1.8, 9/8
A = sqrt(1+E*E)
G = 3*A/E-E/A
# Rounded numerical thresholds and event ages from aperture.py.
# Use the full precision recorded here to reconstruct the corresponding curves.
# P: (K, pressure-to-entropy transition, turn)
TRIAL = {
    1.5: (80.15603028818, 2.320320392984, 3.188211718878),
    2.: (31.34750080321, FIRST, 3.298730351395),
    4.: (14.28381148061, FIRST, 3.475613956388),
    10.: (9.809918727482, FIRST, 3.590551415847),
    inf: (7.866788233334, FIRST, OPEN),
}


def dilog(z):
    if z == 0 or z == 1:
        return z*PLANCK
    if z > .5:
        return PLANCK-log(z)*log(1-z)-dilog(1-z)
    total = 0.
    w = z
    for i in range(1,70):
        total += w/(i*i)
        if w/(i*i) < 1e-16*z:
            break
        w *= z
    return total


def gray(tau):
    """Normalized outgoing entropy and available source entropy per power."""
    def entropy(t):
        return ((1+t)*PLANCK - (1-t)*dilog(1-t) + .5*t*log(t)**2 if t else 0.)
    return entropy(tau)/(tau*PLANCK), (2*PLANCK-entropy(1-tau))/(tau*PLANCK)


def cutoff(rho):
    """Solve E(x)=rho*pi²/6. Used in the low-frequency range only."""
    assert 0 < rho < .7
    energy = rho*PLANCK
    x = energy
    for _ in range(12):
        change = (energy-dilog(-expm1(-x)))*expm1(x)/x
        x += change
        if abs(change) < 1e-13*x:
            break
    assert abs(energy-dilog(-expm1(-x))) < 1e-12*energy
    return x, 2-x*log(-expm1(-x))/energy


class Point(NamedTuple):
    t: float
    alpha: float
    rho: float
    x: float
    C: float
    flux: float
    density: float
    margin: float


def history(P, n=384, const=None, *, K=None, transition=None, turn=None):
    """RK4 in wall proper time at the rounded switches. None for continuous full power."""
    if P is not None and K is None:
        K, transition, turn = TRIAL[P]
    sigma0 = (A-sqrt(A*A-8/E**2))/(2*E)
    row = (sigma0, .40539201703575862, 0., sigma0, 0.)
    arcs = []
    norm = None

    def rhs(state,t,mode):
        sigma,z,Y,p,I = state
        b = A-2*E*sigma
        mu = E*E*(A*A-b*b)
        f = sigma*(G-8*sigma)
        mass = sigma if mode=='full' else p
        V = (sigma-mass)/2
        J = f-6*b*V/E
        alpha = J/f
        rho=x=c=margin=0.
        dp = -f
        if mode!='full':
            if const is None:
                rho = J/(norm*(sigma-V))
                x,c = cutoff(rho)
            else:
                c = const
            limit = (2*c-1)*J
            if mode=='entropy':
                dp = -limit
                margin = P-limit
            elif mode=='down':
                dp = -P
                margin = limit-P
            else:
                dp = P
        density = Y*z**4
        H = sqrt((B+density)**2-1-z*z+mu*z**4)
        v = H+B+density
        clock = b*z/v
        dY = 2*E**3*b*J*clock/v
        return (-J*clock,-H*z,dY,dp*clock,z**4*dY), Point(t,alpha,rho,x,c,I,density,margin)

    def segment(start, end, mode, row):
        if end<=start:
            return row,end
        if mode=='full':
            row = (*row[:3],row[0],row[4])
        t = start
        out = [rhs(row,t,mode)[1]]
        steps = ceil((end-start)*n)
        for i in range(steps):
            goal = start+(end-start)*(i+1)/steps
            def rk(h):
                def shift(k,w):
                    return tuple(u+h*w*v for u,v in zip(row,k,strict=True))
                k1 = rhs(row,t,mode)[0]
                k2 = rhs(shift(k1,.5),t+h/2,mode)[0]
                k3 = rhs(shift(k2,.5),t+h/2,mode)[0]
                k4 = rhs(shift(k3,1),t+h,mode)[0]
                return shift((a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4,strict=True)),1/6)

            def full(h):
                tmp = rk(h)
                return tmp[0]<=tmp[3]
            contact = mode=='up' and full(goal-t)
            if contact:
                lo,hi = 0.,goal-t
                for _ in range(46):
                    middle = (lo+hi)/2
                    if full(middle):
                        hi = middle
                    else:
                        lo = middle
                goal = t+hi
            row = rk(goal-t)
            t = goal
            out.append(rhs(row,t,mode)[1])
            if contact:
                break
        arcs.append((mode,out))
        return row,t

    row,_ = segment(0.,FIRST,'full',row)
    if P is None:
        row,_ = segment(FIRST,OPEN,'full',row)
        segment(OPEN,END,'full',row[:-1]+(0.,))
        return arcs
    norm = K*(G-8*row[0])
    row,_ = segment(FIRST,transition,'down',row)
    row,_ = segment(transition,turn,'entropy',row)
    if P==inf:
        segment(OPEN,END,'full',row[:-1]+(0.,))
    else:
        row,t = segment(turn,OPEN,'up',row)
        assert t==OPEN
        row,t = segment(OPEN,END,'up',row[:-1]+(0.,))
        assert OPEN<t<END
        segment(t,END,'full',row)
    return arcs


def bars():
    def xx(v): return 103+3.81*v
    pieces = [begin, label(0,8,'Pressure limit $P$','marine','west',bold),
              label(103,8,'Required full-spectrum capacity $K$','marine','west',bold)]
    for k in [0,20,40,60,80]:
        pieces += [line(xx(k),22,xx(k),150),label(xx(k),163,str(k))]
    for i,(P,(K,_,_)) in enumerate(TRIAL.items()):
        y = 34+i*26
        col = 'ember' if P==2 else 'tide'
        pieces += [label(87,y,'Unrestricted' if P==inf else f'{P:g}','grey','east'),
                   line(xx(0),y,xx(K),y,col+',line width=11pt'),
                   label(xx(K)+7,y,f'{K:.2f}',col,'west',bold)]
    return ''.join(pieces)+end


def split():
    pieces = [begin, label(0,7,'Entropy per emitted energy, multiplied by material temperature','marine','west',bold)]
    out,local = gray(.1)
    def xx(z):return 145+z*47
    for i,(name,value,col) in enumerate([
            ('Outgoing beam',out,'ember'),('Port correlations',out-local,'grey'),
            ('Available locally',local,'tide')]):
        y = 35+i*29
        pieces += [label(0,y,name,'grey','west'),
                   line(xx(0),y,xx(value),y,col+',line width=12pt'),
                   label(xx(value)+6,y,f'{value:.3f}',col,'west',bold)]
    pieces += [line(xx(0),22,xx(0),105,'marine,line width=.7pt')]
    return ''.join(pieces)+end


def spectral():
    def xx(u): return 33+(log2(u)+10)*41.8
    def yy(y): return 154-(y-2)*17
    pieces = [begin,label(0,6,'Largest local entropy allowance at each fraction of channel power','marine','west',bold)]
    for y in [2,4,6,8]:
        pieces += [line(33,yy(y),451,yy(y)), label(23,yy(y),str(y),'grey','east')]
    for x in (.001,.005,.02,.1,.5,1):
        pieces.append(label(xx(x),168,f'{100*x:g}'+r'\%'))
    us = [2**(-10+i/32) for i in range(321)]
    vals = []
    for u in us:
        if u==1.:
            vals.append(2.)
        elif u<.7:
            vals.append(cutoff(u)[1])
        else:
            lo,hi=0.,56.
            for _ in range(54):
                v=(lo+hi)/2
                if dilog(-expm1(-v))<u*PLANCK:
                    lo=v
                else:
                    hi=v
            vals.append(2-v*log(-expm1(-v))/(u*PLANCK))
    u=.001309265221337
    c=cutoff(u)[1]
    pieces += [curve([xx(x) for x in us],[yy(y) for y in vals],'tide'),
               dot(xx(u),yy(c),'ember'),label(xx(u)+10,yy(c)-3,'$P=2$ at the turn','ember','west',bold),
               label(240,190,r'Share of full thermal power $\rho$ (logarithmic scale)')]
    return ''.join(pieces)+end


def pulse():
    def xx(t):return 37+167*(t-FIRST)
    def yy(y):return 156-121*y
    row = history(2)
    turn = next(vals[-1] for mode,vals in row if mode=='entropy')
    opening = next(vals[0] for mode,vals in row if abs(vals[0].t-OPEN)<1e-9)
    pieces = [begin,label(0,7,'Emitted fraction of the moving power limit','marine','west',bold),
              rf'\fill[wash] {point(xx(OPEN),24)} rectangle {point(xx(END),156)};'+'\n']
    for y in [0.,.25,.5,.75,1.]:
        pieces += [line(37,yy(y),xx(END),yy(y)),label(31,yy(y),f'{100*y:g}'+r'\%','grey','east')]
    for t in [2.24,2.6,3.,3.3,3.67,4.,4.35,4.67]:
        pieces.append(label(xx(t),170,f'{t:g}'))
    for mode,vals in row[1:]:
        part = vals[::4]+[vals[-1]]
        pieces.append(curve([xx(v.t) for v in part],[yy(v.alpha) for v in part],'tide'))
    pieces += [dot(xx(turn.t),yy(turn.alpha),'ember'),dot(xx(OPEN),yy(opening.alpha),'ember'),
               label(xx(turn.t)+11,yy(turn.alpha)-4,r'Turn at 2.77\%','ember','west',bold),
               label(xx(OPEN)+10,yy(.84),r'Opens at 99.02\%','ember','west',bold),
               label(xx(OPEN)+13,yy(.49),'Detector on','grey','west'),
               label(241,190,'Wall age at arrival, measured from first light')]
    return ''.join(pieces)+end


def generate(work):
    for plot in (bars, split, spectral, pulse):
        (work / (plot.__name__+'.tex')).write_text(plot())
