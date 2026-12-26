"""Single angular momentum magnitude per label, exact characteristic reduction.
All lengths are in units of the AdS radius. Python 3.12 standard library.
"""
from dataclasses import dataclass
from functools import lru_cache
from math import cos, exp, fsum, hypot, pi, sin, sqrt
import csv
import sys

e, tension = 1.8, 9/8
A, b0 = hypot(e,1), sqrt(1+e*e-8/e**2)
g = 3*A/e-e/A
sigma0 = (A-b0)/(2*e)
z0 = .40539201703575862
opening, closing = 3.671418026706, 4.671418026706
target = 1.0568242627433
corners = (.52,.60,.635,.697)


@lru_cache(None)
def rule(n):
    """Gauss-Legendre nodes on [0,1]."""
    assert n%2 == 0
    pairs = []
    for i in range(n//2):
        x = cos(pi*(i+.75)/(n+.5))
        for _ in range(12):
            p,q = 1.,x
            for k in range(2,n+1):
                p,q = q,((2*k-1)*x*q-(k-1)*p)/k
            d = n*(p-x*q)/(1-x*x)
            if abs(q/d)<3e-16:
                break
            x -= q/d
        w = 1/((1-x*x)*d*d)
        pairs.extend([((1-x)/2,w),((1+x)/2,w)])
    assert abs(sum(w for _,w in pairs)-1)<2e-14
    return tuple(sorted(pairs))


def quad(fn,a,b,n):
    return (b-a)*fsum(w*fn(a+(b-a)*x) for x,w in rule(n))


def F(z,mu):
    return 1+z*z*(1-mu*z*z)


def front(C,n=32):
    """First light in the initial vacuum, on the clock of the radial reference."""
    if C==1:
        return z0,0.
    L = e**2*(1-C*C)/(b0*b0)
    if L*tension*tension>=1:
        raise ValueError("Leading ray cannot overtake the vacuum wall")
    def gap(z):
        def lag(x):
            v = sqrt(1-L*F(x,8))
            return L/(v*(1+v))
        def travel(x):
            H = sqrt(tension**2-F(x,8))
            return 1/(H*(tension+H))
        return quad(travel,z,z0,n)-quad(lag,z,1/e,n)
    if gap(0)<=0:
        raise ValueError("Leading ray arrives too late")
    a,b = 0.,z0
    for _ in range(55):
        mid = (a+b)/2
        if gap(mid)>0:
            a=mid
        else:
            b=mid
    return mid,quad(lambda x:1/(x*sqrt(tension**2-F(x,8))),mid,z0,n)


def gate(s):
    """h squared and derivative, both zero in the common early history."""
    a,b,c,d = corners
    if s<=a or s>=d:
        return 0.,0.
    if b<=s<=c:
        return 1.,0.
    origin,width = (a,b-a) if s<b else (d,c-d)
    arg = .5*pi*(s-origin)/width
    return sin(arg)**4,2*pi*sin(arg)**3*cos(arg)/width


@dataclass(frozen=True)
class Beam:
    mode: str
    delta: float
    order: int = 16

    def source(self,s):
        h,dh = gate(s) if self.mode=="pulse" else (1.,0.)
        C, Cp = 1-self.delta*h,-self.delta*dh
        if self.mode not in ("force","power","pulse"):
            raise ValueError(self.mode)
        scale = 1/C if self.mode=="force" else 1.
        sigma = g/(8+(g/sigma0-8)*exp(g*s*scale))
        b = A-2*e*sigma
        J = scale*sigma*(g-8*sigma)
        mu = e*e*(A*A-b*b)
        ms = -4*e**3*b*J
        L = e*e*(1-C*C)/(b*b)
        Ls = (L*ms/e**2-2*e*e*C*Cp)/(b*b)
        return C,b,J,mu,ms,L,Ls

    def evaluate(self,s,z,Y):
        C,b,J,mu,ms,L,Ls = self.source(s)
        lapse = 1/b
        if L or Ls:
            lapse += .5*quad(lambda x:(Ls-ms*L*L*x**4)/(1-L*F(x,mu))**1.5,z,1/e,self.order)
        S,fr = tension+Y*z**4,F(z,mu)
        H,v = sqrt(S*S-fr),sqrt(1-L*fr)
        if lapse<=0 or v*S<=H or z<=0:
            raise ValueError("Stream order, incidence or radius test failed")
        time = lapse*fr/(z*(S-H/v))
        redshift = b*z*(S-H*v)/fr
        coswall = (S*v-H)/(S-H*v)
        yield_s = 2*e**3*J*redshift/z
        assert abs(yield_s+ms/(2*(S+H*coswall)))<3e-13
        return time,H,yield_s,b*lapse,coswall,redshift

    def velocity(self,s,state):
        z,Y = state[:2]
        time,H,dY,*_ = self.evaluate(s,z,Y)
        return -z*H*time,dY,time,z**4*dY,z*dY,H*z*Y*time

    def step(self,s,state,h):
        def move(v,k):
            return tuple(x+k*y for x,y in zip(state,v))
        a = self.velocity(s,state)
        b = self.velocity(s+h/2,move(a,h/2))
        c = self.velocity(s+h/2,move(b,h/2))
        d = self.velocity(s+h,move(c,h))
        return tuple(x+h*(u+2*v+2*w+y)/6 for x,u,v,w,y in zip(state,a,b,c,d))


@dataclass
class Sample:
    t: float
    s: float
    z: float
    Y: float
    rho: float
    mu: float
    flux: float
    arrival_cosine: float
    shift: float
    jacobian: float
    integral: float
    heat: float
    work: float


def solve(beam,ages=(opening,closing),n=512,own=False):
    """RK4 in source proper time. Integral columns reset at each requested age."""
    z,t0 = front(beam.source(0)[0],max(32,beam.order))
    state = z,0.,t0,0.,0.,0.
    s = 0.
    out = []
    for age in ages:
        goal = age+t0 if own else age
        assert goal>=state[2]-1e-13
        energy = state[0]*state[1]
        state = *state[:3],0.,0.,0.
        while state[2]<goal-2e-14:
            h = min(1/n,.025/beam.evaluate(s,*state[:2])[0])
            stop = next((v for v in corners if v>s),2.)
            end = min(stop,s+h)
            if end<=s:
                raise ValueError("Unreachable age")
            step = beam.step(s,state,end-s)
            if step[2]>goal:
                lo,hi = s,end
                for _ in range(47):
                    mid = (lo+hi)/2
                    step = beam.step(s,state,mid-s)
                    if step[2]<goal:
                        lo=mid
                    else:
                        hi=mid
                end=mid
            s,state = end,step
        z,Y,t,I,heat,work = state
        assert abs(t-goal)<1e-11
        assert abs(z*Y-energy-heat+work)<2e-7
        dt,H,dY,K,v,D = beam.evaluate(s,z,Y)
        out.append(Sample(t,s,z,Y,Y*z**4,beam.source(s)[3],z**4*dY/dt,v,D,K,I,heat,work))
    return t0,out


def match(mode,n=512,order=16,own=False):
    ref = solve(Beam("power",0.,order),n=n)[1][-1].integral
    lo,hi = 0.,(.01 if mode=="pulse" else .08)
    def gap(delta):
        return solve(Beam(mode,delta,order),n=n,own=own)[1][-1].integral/ref-target
    a,b = gap(lo),gap(hi)
    assert a<0<b
    for _ in range(20):
        mid = (lo*b-hi*a)/(b-a)
        r = gap(mid)
        if abs(r)<2e-13:
            return mid
        if r<0:
            lo,a=mid,r
        else:
            hi,b=mid,r
    raise RuntimeError("No threshold found")


def survey(n=2048,order=16):
    _,(_,ref)=solve(Beam("power",0.,order),n=n)
    for mode in ("force","power","pulse"):
        root = match(mode,n,order)
        for delta in (0.,.001,.005,.01,root):
            beam = Beam(mode,delta,order)
            t,(a,b) = solve(beam,n=n)
            own = solve(beam,n=n,own=True)[1][-1] if t else b
            yield [mode,delta,t,a.s,b.s,b.integral/ref.integral,own.integral/ref.integral,
                   b.rho/ref.rho,b.Y/ref.Y,b.heat,b.work,a.mu,b.mu]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["mode","peak_deficit","delay","s_open","s_close","mean_ratio","own_ratio",
                     "density_ratio","yield_ratio","heat","work","mass_open","mass_close"])
    for mode,*row in survey():
        writer.writerow([mode]+[format(v,".14g") for v in row])
