"""Recover the wall coefficients using only classical trace and total stress histories."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import simpson

if not __debug__:
    raise SystemExit('Enable assertions')


def dot(a,b):
    return (a*b).sum(axis=1)


def cross(a,b):
    return dot(a[:,::2],b[:,1::2])-dot(a[:,1::2],b[:,::2])


class History:
    def __init__(self, data, degree, stride=1, pressure_bias=0.):
        assert stride in (1,2,4,8) and degree in (4,5)
        self.stride = stride
        self.t,self.R,self.rho,p = (data[name][::stride] for name in ('tau','R','rho','p'))
        self.p = p*(1+pressure_bias)
        self.x,self.v,self.S = (np.stack([data[tag+j][::stride] for j in 'abcd'],axis=1)
                                for tag in ('','v','s'))
        self.y = dot(self.x,self.x)
        self.dy = 2*dot(self.x,self.v)
        self.volume = self.R**3
        angular = np.array([63,63,degree*(degree+2),degree*(degree+2)])
        self.D = dot(self.x,angular*self.x)/self.R**2
        assert np.all(np.diff(self.t)>0)
        assert np.allclose(data['u'][::stride],np.arange(len(self.t))*stride/4000)

    def interval(self,lo,hi):
        assert 0<=lo<hi<len(self.t)*self.stride
        assert lo%self.stride==hi%self.stride==0
        return slice(lo//self.stride,hi//self.stride+1)

    def calibrate(self):
        # Copy-rotation current and cold initial stress determine Z and H=Z*mu^2.
        sl = self.interval(0,160)
        q = (self.volume*cross(self.x,self.v))[sl]
        source = (self.volume*cross(self.x,self.S-self.v))[sl]
        assert q[-1]!=q[0]
        Z = simpson(source,x=self.t[sl])/(q[-1]-q[0])
        sl = self.interval(80,160)
        diff = (self.rho-self.p)/2-2*Z*self.D/3
        H = simpson(diff[sl],x=self.t[sl])/simpson(self.y[sl],x=self.t[sl])
        return Z,H

    def rows(self,Z,H,lo,hi):
        # A, C and B are the two regressors and their predicted combination.
        trace = self.rho-3*self.p-2*Z*(self.D-dot(self.v,self.v))-4*H*self.y
        f = self.volume*(dot(self.x,self.S-self.v)-Z*self.D-H*self.y+Z*dot(self.v,self.v))
        g = self.volume*Z*self.dy/2
        h = self.volume*self.y*trace/2
        result = []
        for start in range(lo,hi,80):
            sl = self.interval(start,start+80)
            t = self.t[sl]
            length = t[-1]-t[0]
            x = (t-t[0])/length
            w = x**3*(1-x)**3
            dw = 3*x*x*(1-x)**2*(1-2*x)/length
            a = w*f[sl]+dw*g[sl]
            b = self.y[sl]*a+self.dy[sl]*w*g[sl]
            result.append([simpson(a,x=t),simpson(w*h[sl],x=t),simpson(b,x=t)])
        return np.array(result)

    def fit(self):
        Z,H = self.calibrate()
        rows = self.rows(Z,H,240,560)
        M = rows[:,:2]
        sol,_,rank,_ = np.linalg.lstsq(M,rows[:,2],rcond=None)
        assert rank==2 and Z>0 and H>0 and min(sol)>0
        condition = np.linalg.cond(M/np.linalg.norm(M,axis=0))
        return np.array([Z,H,*sol]),condition

    def residual(self,fit,lo,hi):
        Z,H,c,r = fit
        m = self.rows(Z,H,lo,hi)
        return np.linalg.norm(m[:,2]-m[:,:2]@[c,r])/np.linalg.norm(m[:,2])


def experiment(data,holdout=None):
    print('stride, pressure bias, Z, mu^2, threshold, exponent, condition, fit residual, later residual')
    for stride,bias in [(1,0.),(2,0.),(4,0.),(8,0.),(1,1.e-5),(1,1.e-4),(1,1.e-3)]:
        model = History(data,5,stride,bias)
        fit,cond = model.fit()
        Z,H,c,r = fit
        train = model.residual(fit,240,560)
        test = model.residual(fit,560,1600)
        print(stride,bias,Z,H/Z,np.sqrt(c),r,cond,train,test)
        if (stride,bias)==(1,0.):
            assert abs(Z-.05)<1.e-8 and abs(H/Z-64)<1.e-4
            assert abs(np.sqrt(c)-.0055)<1.e-7 and abs(r-3)<1.e-4
            assert 20<cond<40 and train<1.e-6 and test<1.e-5
            if holdout is not None:
                gap = History(holdout,4).residual(fit,240,1600)
                print('Degree-four A transfer residual',gap)
                assert gap<1.e-5
        if stride==8:
            assert test>.001
        if bias==1.e-3:
            assert test>.05


if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from surface import run
    assert sys.argv[1:] in ([],['--transfer'])
    b = run(320,200,1.e-12,mu=8.,degree=5,modes=256,xi=1.e-4,samples=4)
    a = None
    if '--transfer' in sys.argv:
        a = run(320,0,3.16e-9,mu=8.,degree=4,modes=128,xi=1.e-4,samples=4)
    experiment(b,a)
