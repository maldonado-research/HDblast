"""A local independent integration at a selection of crossing times. See README."""
import numpy as np
import json
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
L=50e-6/1.973269804e-16
omega=np.sqrt(.303*np.sqrt(6)*2.435e18/L*np.sqrt(2e-27))
mu=.000511/omega


def make_curve(record):
    pts=record['knots'][:record['cross_index']-record['first_index']+1]
    t=np.array([r['t'] for r in pts])
    scale=omega*L
    s=(t-t[-1])*scale
    curve=CubicHermiteSpline(s,[r['state'] for r in pts],
                            np.array([r['derivative'] for r in pts])/scale)
    def event(s):
        g=curve(s)
        return g[1:5]@g[1:5]/(2e-27*g[0]**4)-1
    star=brentq(event,s[-2],0,xtol=1e-13)
    a0=curve(star)[0]
    y=curve(star)[3:5]
    p=y/np.linalg.norm(y)/(a0**2*np.sqrt(2e-27))
    def sample(s):
        g=curve(s+star)
        return g[0]/a0,g[3:5]@p
    return sample


def program(record,time,sign,tol):
    sample=make_curve(record)
    transverse=np.arange(1,9)*.1
    shape=(8,2,2)
    identity=np.broadcast_to(np.eye(2),shape).astype(complex)
    def H(b,alpha):
        z=transverse+1j*sign*mu*alpha
        return np.stack([np.full(8,b),z.conj(),z,np.full(8,-b)],axis=1).reshape(shape)
    def rhs(b,y):
        alpha,v=sample(y[0].real)
        propagator=y[1:].reshape(shape)
        return np.concatenate([[alpha/v],(-1j/v*(H(b,alpha)@propagator)).ravel()])
    def state(b):
        run=solve_ivp(rhs,[0,b],np.concatenate([[time],identity.ravel()]),method='DOP853',
                      rtol=tol,atol=tol*.01)
        if not run.success:raise ArithmeticError(run.message)
        z=run.y[:,-1]
        s=z[0].real
        if not -3200<s<0:raise ArithmeticError('interval')
        U=z[1:].reshape(shape)
        if np.max(abs(U.conj().transpose(0,2,1)@U-identity))>20*tol:
            raise ArithmeticError('unitarity')
        eig=np.linalg.eigh(H(b,sample(s)[0]))[1]
        return U.conj().transpose(0,2,1)@eig[:,:,int(b>0):int(b>0)+1]
    left,right=state(-10),state(10)
    return np.abs(np.sum(right.conj()*left,axis=(1,2)))


def run(data):
    result=[]
    for name,case in sorted(data.items()):
        for time in [-3180,-1600,-20]:
            for sign in [-1,1]:
                a=program(case,time,sign,2e-9)
                b=program(case,time,sign,2e-11)
                delta=max(abs(a-b))
                if delta>1.e-7:raise ArithmeticError('refinement')
                result.append(dict(case=name,s=time,sign=sign,amplitude=b.tolist(),
                                   difference=delta))
    print('sampled minimum amplitudes',np.min([r['amplitude'] for r in result],axis=0),
          'maximum tolerance change',max(r['difference'] for r in result))
    return result


if __name__=='__main__':
    rows=run(json.loads((HERE/'early.json').read_text())['inputs'])
    reference=json.loads((HERE/'spin.json').read_text())
    floors=np.array([.188,.176,.157,.134,.108,.082,.057,.034])
    if len(rows)!=24:raise ArithmeticError('sample count')
    for row,ref in zip(rows,reference,strict=True):
        if not all(row[k]==ref[k] for k in ('case','s','sign')):
            raise ArithmeticError('sampled cases')
        if not np.all(np.array(row['amplitude'])>floors):
            raise ArithmeticError('sample floors')
        np.testing.assert_allclose(row['amplitude'],ref['amplitude'],rtol=1e-8,atol=1e-10)
