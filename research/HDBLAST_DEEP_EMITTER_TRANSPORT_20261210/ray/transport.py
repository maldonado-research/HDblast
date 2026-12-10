"""Radial test-signal transport from an ordinary dust source to a tension-only receiver in SAdS5."""
from bisect import bisect_right
from math import atan, exp, log, sqrt


def rk4(rhs, t, y, h):
    k1 = rhs(t, y)
    k2 = rhs(t+h/2, tuple(a+h*b/2 for a,b in zip(y,k1)))
    k3 = rhs(t+h/2, tuple(a+h*b/2 for a,b in zip(y,k2)))
    k4 = rhs(t+h, tuple(a+h*b for a,b in zip(y,k3)))
    return tuple(a+h*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4))


class History:
    """Uniform RK4 history with cubic Hermite interpolation for proper-clock queries."""
    def __init__(self, rhs, initial, end, n):
        self.step = end/n
        self.end = end
        self.nodes = [initial]
        self.slopes = [rhs(0., initial)]
        for i in range(n):
            y = rk4(rhs, i*self.step, self.nodes[-1], self.step)
            self.nodes.append(y)
            self.slopes.append(rhs((i+1)*self.step, y))

    def __call__(self, t):
        if not 0 <= t <= self.end:
            raise ValueError('Time outside tabulated history')
        if t == self.end: return self.nodes[-1]
        h = self.step
        i = min(int(t/h),len(self.nodes)-2)
        s = (t-i*h)/h
        return tuple((1-s)**2*((1+2*s)*left + s*h*dl) + s*s*((3-2*s)*right+(s-1)*h*dr)
                     for left,right,dl,dr in zip(self.nodes[i],self.nodes[i+1],self.slopes[i],self.slopes[i+1]))


def root(function, lo, hi):
    fl,fh=function(lo),function(hi)
    if fl == 0: return lo
    if fh == 0: return hi
    if fl*fh>0: raise ValueError('Root is not bracketed')
    for _ in range(55):
        mid=(lo+hi)/2
        val=function(mid)
        if val==0: return mid
        if (val>0)==(fl>0): lo=mid
        else: hi=mid
    return (lo+hi)/2


class RayMap:
    """The registered mu=4, a_init=2 launch. tau=0 and sigma=0 are on the same static slice."""
    def __init__(self, radius, energy, n=1600):
        self.radius, self.energy, self.mu = radius, energy, 4.
        self.h = sqrt((sqrt(17.)-1.)/2.)
        self.b = sqrt(1+self.h**2)
        self.k = sqrt(17.)/self.h
        self.horizon_tau = sqrt(4.-self.h**2)
        if abs(self.source_beta(radius)-sqrt(self.f(radius)))>1e-10:
            raise ValueError('Source at rest fails its ordinary dust junction')
        # The checkpoint is the first source horizon crossing. The extra bound
        # extends only the regular advanced-time history far enough to bracket it.
        self.source = History(self.dust_rhs, (radius,0.,self.tortoise(radius)), .2,n)
        self.horizon_sigma = root(lambda s:self.source(s)[0]-self.h,0.,self.source.end)
        self.receiver = History(self.receiver_rhs, (self.tortoise(2.),), self.horizon_tau,n)
        # Provide short local time brackets for repeated inversions of W or V.
        step=self.receiver.step
        self.negative_labels = [-self.label(*self.receiver_state(i*step if i<n else self.horizon_tau))[0] for i in range(n+1)]
        if any(y<=x for x,y in zip(self.negative_labels,self.negative_labels[1:])):
            raise ArithmeticError('Outgoing ray labels did not order the receiver events')

    def f(self,r): return (r-self.h)*(r+self.h)*(r*r+self.b**2)/(r*r)

    def tortoise(self,r):
        return log(abs((r-self.h)/(r+self.h)))/(2*self.k) + self.b*atan(r/self.b)/sqrt(17.)

    def source_beta(self,r): return self.mu/(4*self.energy)-self.energy/r**2

    def dust_rhs(self,t,state):
        r,v,V=state
        beta=self.source_beta(r)
        accel=2*self.energy*beta/r**3 - r - self.mu/r**3
        return v,accel,1/(beta-v)

    def receiver_rhs(self,tau,state):
        r=sqrt(4.-tau*tau)
        return (r/(r*r+tau),)

    def receiver_state(self,tau):
        r=sqrt(4.-tau*tau)
        return r,-tau/r,self.receiver(tau)[0],r

    def source_state(self,sigma):
        r,v,V=self.source(sigma)
        return r,v,V,self.source_beta(r)

    def label(self,r,v,V,beta):
        factor=exp(2*self.b/self.h*atan(r/self.b)-self.k*V)
        W=(r-self.h)/(r+self.h)*factor
        dW=-self.k*factor*r*r*(beta-v)/((r+self.h)**2*(r*r+self.b**2))
        return W,dW

    def arrival(self, W):
        """Invert a signed outgoing-ray label on the receiver's exterior history."""
        if abs(W) < 2e-15:
            return self.horizon_tau
        i = min(max(bisect_right(self.negative_labels,-W)-1,0),len(self.negative_labels)-2)
        low = self.receiver.step*i
        high = self.horizon_tau if i+2==len(self.negative_labels) else self.receiver.step*(i+1)
        return root(lambda t:self.label(*self.receiver_state(t))[0]-W,low,high)

    def ray(self,sigma):
        """Return (arrival receiver proper time, receiver/emitter local frequency ratio)."""
        if not 0 <= sigma <= self.horizon_sigma:
            raise ValueError('Emission must belong to the registered exterior interval')
        W,dW = self.label(*self.source_state(sigma))
        tau = self.horizon_tau if sigma==self.horizon_sigma else self.arrival(W)
        return tau,self.label(*self.receiver_state(tau))[1]/dW
