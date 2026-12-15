"""Direct finite-time helicity and angular quadrature. See spectrum.md."""
import argparse
import csv
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
MU, G, QI = .01, 5.1e-7, 20
KAP = sqrt(1-4*MU**2)
P0, EDGE = KAP/2, MU**2/(1+KAP)
WINDOWS = ('box','hann','odd')
RATIOS = [0.] + [10**(i/10) for i in range(-130,1)] + [2.]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def panel(n):
    x,w = leggauss(n)
    p = legvander(x,n)
    u = p[:,1:].copy()
    u[:,0] += 1
    u[:,1:] -= p[:,:-2]
    return (1+x)/2, w/2, .25*(u @ p[:,:-1].T)*w


class Spectrum:
    def __init__(self,eta,T,order):
        self.eta, self.T = eta,T
        r,w,A = panel(order)
        self.x,self.wx = leggauss(order)
        z = T*r
        self.P = P0*np.exp(z)
        self.birth = 160*eta/pi*self.P**2*(T*w)
        d = np.exp(z/2)*np.expm1((T-z)/2)
        self.L = 2*d/(G*QI)
        self.t = self.L[:,None]*r
        a = (np.exp(z[:,None]/2)+d[:,None]*r)**2
        P = self.P[:,None]
        omega = np.hypot(P,a*MU)
        gap = (a*MU)**2/(omega+P)
        phase = self.L[:,None]*(gap @ A.T)
        h = np.sin(pi*r)**2
        weights = np.array([np.ones_like(h),h,h*np.sin(2*pi*r)])*w
        helicity = np.stack([np.sqrt(gap/omega),np.sqrt((omega+P)/omega)])
        # z, helicity, window, conformal time
        self.amplitudes = (helicity.transpose(1,0,2)[:,:,None,:]*weights[None,None,:,:]
                           *np.exp(1j*phase)[:,None,None,:]*self.L[:,None,None,None])
        self.amplitudes = self.amplitudes.reshape(order,6,order)

    def evaluate(self,ratio):
        k = EDGE*ratio
        assert 0<=k<P0
        P,x = self.P[:,None],self.x
        d = k*k*(1-x*x)/(4*P)
        e = np.exp(-1j*k*self.t[:,:,None]*(1+x))
        V = np.abs(self.amplitudes @ e)**2
        result = ((P+k*x-d)[:,None,:]*V[:,:3,:]+d[:,None,:]*V[:,3:,:]) @ self.wx
        return self.birth @ result

    def limits(self):
        A = self.amplitudes[:,:3,:].sum(axis=-1)
        D = -1j*(self.t[:,None,:]*self.amplitudes[:,:3,:]).sum(axis=-1)
        return (2*self.birth*self.P @ (np.abs(A)**2),
                4*self.birth*self.P @ (A.conj()*D).real)

    def summary(self,D0,Y0):
        c = 4/(2*pi*pi*D0)
        aH = G*QI*exp(-self.T/2)
        A,B = self.limits()
        np.testing.assert_allclose(A,self.evaluate(0),rtol=1e-10)
        r,w,_ = panel(28)
        def moments(lo,hi):
            k = lo+(hi-lo)*r
            f = np.stack([self.evaluate(x/EDGE) for x in k])
            return c*(hi-lo)*(w*k @ f),c*(hi-lo)*(w*k*k @ f)
        N,E = moments(0,EDGE)
        _,outside = moments(0,min(aH,EDGE))
        for i,gate in enumerate(WINDOWS):
            def residual(logratio):
                ratio = exp(logratio)
                return self.evaluate(ratio)[i]/(EDGE*ratio)-1
            root = exp(brentq(residual,-40,0,xtol=1e-13))
            assert abs(residual(np.log(root)))<5e-10
            count,heat = moments(0,EDGE*root)
            yield (self.eta,gate,self.T,A[i],B[i],root,root*EDGE/aH,
                   N[i],E[i],E[i]/Y0,count[i]/N[i],heat[i]/E[i],outside[i]/E[i])


def check(path,fields,records,write):
    if write:
        with path.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(fields)
            w.writerows([[v if isinstance(v,str) else format(v,'.14g') for v in row]
                         for row in records])
    saved = read(path)
    assert list(saved[0])==fields and len(saved)==len(records)
    for row,ref in zip(saved,records,strict=True):
        assert row['window']==ref[1]
    np.testing.assert_allclose([[float(r[k]) for k in fields if k!='window'] for r in saved],
                               [list(r[:1])+list(r[2:]) for r in records],rtol=1e-8,atol=0)
    print('Checked',len(records),path.name)


def main(write):
    seed, = [r for r in read(HERE.parent/'HDBLAST_SEQUENCE_20261215'/'late.csv')
             if (r['case'],r['stretch'],r['drag'],r['start'],r['q0'],r['model'])==
             ('0-16384','1','0.3','20','0.333333333333','sweep')]
    D0,Y0 = 160*float(seed['beta'])/(8*pi**2),400*(1-float(seed['hidden_start']))
    data,stats = [],[]
    for d in read(HERE.parent/'HDBLAST_PLASMA_20261215'/'duration.csv'):
        eta,T = float(d['eta']),float(d['horizon'])
        prev = None
        for n in (16,24):
            s = Spectrum(eta,T,n)
            table = np.stack([s.evaluate(x) for x in RATIOS])
            rows = list(s.summary(D0,Y0))
            nums = np.array([row[2:] for row in rows])
            if prev is not None:
                for value,ref in zip((table,nums),prev):
                    np.testing.assert_allclose(value,ref,rtol=1e-8,atol=0)
                    print('eta, largest relative change',eta,np.max(abs(value/ref-1)))
            prev = table,nums
        assert np.all(table>0) and np.all(table[-2]/EDGE<1)
        for i,gate in enumerate(WINDOWS):
            f = table[1:-1,i]/(np.array(RATIOS[1:-1])*EDGE)
            assert f[0]>1 and np.sum(np.diff(f>1))==1
            data.extend((eta,gate,r,y) for r,y in zip(RATIOS,table[:,i]))
        stats.extend(rows)
    check(HERE/'spectrum.csv','eta window ratio kf'.split(),data,write)
    fields = ('eta window horizon coefficient slope crossing_ratio crossing_to_aH '
              'soft_count soft_energy energy_to_initial count_below_crossing '
              'energy_below_crossing energy_below_aH').split()
    check(HERE/'soft.csv',fields,stats,write)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
