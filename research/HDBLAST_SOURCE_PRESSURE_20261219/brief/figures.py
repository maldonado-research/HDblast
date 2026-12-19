"""Recompute plotted histories on the wall clock. Standard library only."""
from math import ceil, sqrt
from typing import NamedTuple
from draw import begin, end, label, line, curve, dot, bold, point

e, B = 1.8, 9/8
A = sqrt(1+e**2)
C = 2*A-1/A
g = 3*A/e-e/A
S = 2.2377428738681
OPEN = 3.671418026706
END = OPEN+1
K = 2
VALUE = .988496907515444
# Pressure reversal times on the wall, rounded from the numerical trials.
SWITCH = {.25:3.30350892, .5:3.01063246, 1.:2.99028510, 2.:3.27630298, 4.:3.45651572}


class Point(NamedTuple):
    t: float
    sigma: float
    pressure: float
    floor: float
    alpha: float
    slope: float
    age: float
    flux: float
    density: float
    change: float
    ramp: float


def history(rate, n=384, *, turn=None, gap=None):
    """Use 'full', 'old', 'gap' with its deficit, a trial or a rate with its turn age."""
    sigma0 = (A-sqrt(A*A-8/e**2))/(2*e)
    row = (sigma0, .40539201703575862, 0., 0., sigma0, 0.)
    samples = []

    def fields(state, t, mode):
        sigma,z,Y,u,p,q = state
        b = A-2*e*sigma
        mu = e**2*(A*A-b*b)
        f = sigma*(g-8*sigma)
        D = e*f/(3*b)
        floor = sigma-D
        rho = Y*z**4
        H = sqrt((B+rho)**2-1-z*z+mu*z**4)
        x = B+rho+H
        clock = b*z/x
        h = (A*C/b**2-1)/3
        if mode in ('down','up'):
            alpha = (p-floor)/D
            dp = -rate if mode=='down' else rate
            ramp = 0.
        elif mode=='gap':
            # An instantaneous change to a fixed deficit, with free restart.
            p = sigma-gap
            alpha = 1-gap/D
            dp = -alpha*f
            ramp = 0.
        else:
            alpha = {'full':1., 'off':0., 'fall':1-K*(t-S), 'rise':VALUE+K*(t-OPEN)}[mode]
            p = floor+alpha*D
            ramp = {'fall':-K, 'rise':K}.get(mode,0.)*D/clock
            dp = ramp-f*alpha*(h+(1-h)*alpha)
        loss = f*alpha*clock
        gain = 2*e**3*b*loss/x
        flux = gain*z**4
        vals = -loss,-H*z,gain,clock,dp*clock,flux
        return vals,Point(t,sigma,p,floor,alpha,dp,u,flux,rho,q,ramp)

    def segment(start, finish, mode, row):
        # Keep both one-sided pressure rates at every corner.
        t = start
        out = [fields(row, t, mode)[1]]
        assert finish > start
        steps = ceil((finish-start)*n)
        for i in range(steps):
            target = start+(finish-start)*(i+1)/steps
            def rk(dt):
                def shift(k,c):
                    return tuple(y+c*dt*a for y,a in zip(row,k,strict=True))
                k1 = fields(row,t,mode)[0]
                k2 = fields(shift(k1,.5),t+dt/2,mode)[0]
                k3 = fields(shift(k2,.5),t+dt/2,mode)[0]
                k4 = fields(shift(k3,1),t+dt,mode)[0]
                return shift(tuple(a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4,strict=True)),1/6)

            def reached(dt):
                if mode not in ('up','down'):
                    return False
                a = fields(rk(dt),t+dt,mode)[1].alpha
                return a<=0 if mode=='down' else a>=1
            hit = reached(target-t)
            if hit:
                lo,hi = 0.,target-t
                for _ in range(45):
                    mid=(lo+hi)/2
                    if reached(mid):
                        hi = mid
                    else:
                        lo = mid
                target = t+hi
            row = rk(target-t)
            t = target
            out.append(fields(row,t,mode)[1])
            if hit:
                break
        samples.append((mode,out))
        if hit and finish>t:
            return segment(t, finish, 'off' if mode=='down' else 'full',row)
        return row,mode

    row,_ = segment(0.,S,'full',row)
    if rate=='old':
        row,_ = segment(S,S+1/K,'fall',row)
        row,_ = segment(S+1/K,OPEN-VALUE/K,'off',row)
        row,_ = segment(OPEN-VALUE/K,OPEN,'rise',row)
        row = row[:-1]+(0.,)
        resume = OPEN+(1-VALUE)/K
        row,_ = segment(OPEN,resume,'rise',row)
        segment(resume,END,'full',row)
    elif rate in ('full','gap'):
        row,_ = segment(S,OPEN,rate,row)
        segment(OPEN,END,'full',row[:-1]+(0.,))
    else:
        if turn is None:
            turn = SWITCH[rate]
        row,_ = segment(S,turn,'down',row)
        row,mode = segment(turn,OPEN,'up',row)
        segment(OPEN,END,mode,row[:-1]+(0.,))
    return samples


def events(h):
    data = [a for mode,points in h for a in points]
    return data[-1],min(data,key=lambda a:abs(a.t-OPEN))


def panel(x0,x1,y0,y1,xticks,yticks,y_title,x_title,span=None,height=140):
    l,r = 43,452
    t,b = 21,height+21
    def x(v):
        return l+(r-l)*(v-x0)/(x1-x0)
    def y(v):
        return b-(b-t)*(v-y0)/(y1-y0)
    s = begin+label(0,4,y_title,'marine','west',bold)
    if span:
        s += r'\fill[wash] '+point(x(span[0]),t)+' rectangle '+point(x(span[1]),b)+';\n'
        s += label((x(span[0])+x(span[1]))/2,4,span[2],'tide',opt=bold)
    for v,txt in yticks:
        s += line(l,y(v),r,y(v),'grey,line width=.55pt' if v==0 else 'mist,line width=.55pt')
        s += label(l-6,y(v),txt,anchor='east')
    for v,txt in xticks:
        s += line(x(v),b,x(v),b+3)
        s += label(x(v),b+13,txt)
    s += label((l+r)/2,b+32,x_title,'marine')
    return s,x,y


def graph(h,x,y,key,style='tide',skip=1):
    s = ''
    for mode,p in h[skip:]:
        cut = p[:-1:max(1,len(p)//48)]+p[-1:]
        s += curve([x(a.t) for a in cut],[y(getattr(a,key)) for a in cut],style)
    return s


ticks=[(S,'2.238'),(2.8,'2.8'),(3.2,'3.2'),(OPEN,'3.671'),(4.2,'4.2'),(END,'4.671')]
span=(OPEN,END,'Detector on')


def first(h):
    s,x,y=panel(S,END,.02,.11,ticks,[(v/100,'%.2f'%(v/100)) for v in (2,4,6,8,10)],
                'Emitter pressure in model units','Wall age since first light',span,height=150)
    s+=graph(h,x,y,'floor','grey,densely dashed')
    s+=graph(h,x,y,'sigma','ember,densely dashed')
    s+=graph(h,x,y,'pressure')
    s+=label(x(3.15),y(.103),'Full power','ember')
    s+=label(x(4.14),y(.043),'Emission stops at this limit','grey')
    s+=label(x(2.89),y(.047),'Off','tide',opt=bold)
    s+=label(x(2.74),y(.074),'Lower','tide',opt=bold)
    s+=label(x(3.49),y(.066),'Raise','tide',opt=bold)
    s+=label(x(4.13),y(.074),'Follow the limit','tide',opt=bold)
    for m,p in h:
        if m in ('down','off') or m=='up' and p[-1].t>OPEN:
            s+=dot(x(p[-1].t),y(p[-1].pressure))
    return s+end


def signed(old):
    s,x,y=panel(S,END,-1.5,1.8,ticks,[(v,'0' if not v else f'${v:+.1f}$') for v in (-1.5,-1.,-.5,0,.5,1.,1.5)],
                'Pressure change per unit emitter time','Wall age since first light',span,height=132)
    for m,p in old[1:]:
        col='ember' if m=='fall' else ('tide' if m=='rise' else 'marine')
        s+=graph([(m,p)],x,y,'slope',col,skip=0)
    s+=label(x(2.49),y(-.68),'Falling','ember',opt=bold)
    s+=label(x(2.955),y(.37),'Off','marine')
    s+=label(x(3.43),y(1.14),'Rising','tide',opt=bold)
    s+=label(x(4.17),y(-.58),'At full power','marine')
    s+=dot(x(old[-2][1][-1].t),y(old[-2][1][-1].slope))
    s+=label(x(3.76),y(1.2),r'Peak  +1.5744','tide','west',bold)
    return s+end


def fractions(trials):
    s,x,y=panel(S,3.9,-.005,1.05,[(S,'2.238'),(2.6,'2.6'),(3.,'3.0'),(3.35,'3.35'),(OPEN,'3.671'),(3.9,'3.9')],
                [(v/100,str(v)+r'\%') for v in (0,25,50,75,100)],
                'Emitted fraction of the local power limit','Wall age since first light',height=125)
    s+=line(x(OPEN),y(0),x(OPEN),y(1.05),'grey,densely dotted,line width=.9pt')
    for k,col in ((4,'grey,dotted'),(1,'tide'),(.25,'ember,densely dashed')):
        s+=graph([(m,[a for a in p if a.t <= 3.9]) for m,p in trials[k]],x,y,'alpha',col)
    s+=label(x(2.81),y(.685),r'$P=0.25$','ember')
    s+=label(x(2.96),y(.32),r'$P=1$','tide')
    s+=label(x(3.32),y(.13),r'$P=4$','grey')
    s+=label(x(3.73),y(.4),'Opening','grey',opt=r',rotate=90')
    return s+end


def comparison(trials,baseline):
    base=events(baseline)[0]
    s=begin+label(0,5,'Rate limit','marine','west',bold)
    s+=label(153,5,'Mean flux gain','tide',opt=bold)
    s+=label(354,5,'Closing density loss','ember',opt=bold)
    for i,k in enumerate(SWITCH):
        t=events(trials[k])[0]
        left=100*(t.change/base.change-1)
        right=100*(1-t.density/base.density)
        yy=28+i*22
        s+=label(42,yy,str(k),'marine','east')
        for x,val,col in [(65,left,'tide'),(263,right,'ember')]:
            s+=line(x,yy,x+8*val,yy,col+',line width=8pt')
            s+=label(x+8*val+6,yy,f'{val:.2f}'+r'\%',col,'west')
    return s+end


def generate(work):
    trials={k:history(k) for k in SWITCH}
    charts={'start':first(trials[1]),'signed':signed(history('old')),
            'fractions':fractions(trials),'comparison':comparison(trials,history('full'))}
    for key,contents in charts.items():
        (work/(key+'.tex')).write_text(contents+'\n')
