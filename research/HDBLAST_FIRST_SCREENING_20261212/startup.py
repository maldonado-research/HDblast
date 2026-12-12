"""Resolve the tiny initial sign change from the magnetic curl, before pair creation."""
import json
from math import sqrt
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parent


def check(data,key):
    d=data['inputs'][key]
    c=d['crossings']['contact']
    rate=data['rate']
    t1,j1=d['incident'][1]
    seed=sqrt(1e-35)
    def rhs(s,z):
        a,H,phi,u,m,x,y,A=z
        b=95*((1e6*phi)**2+.01)**(-.1)/(1+(1e6*phi/69)**2)
        j=j1*s/(rate*t1)
        h=phi/.0012
        V=.01272*h*h*(3-2*h)
        e=V+u*u/2+1e-60*(x*x+y*y)*(c['a']/a)**4
        F,R=j*j,(j-b*u)**2
        return [a*H/rate,(1/a**2-2*m/a**4-3*(1+e)*u*u-F-R)/rate,u/rate,
                (2*b*j-(b*b+3*H)*u-6*.01272/.0012*h*(1-h))/rate,
                -2*a**4*((1+e+H)*F-(1+e-H)*R)/rate,
                3*y/(a*rate),(d['B']*u-3/a)*x/rate,y*c['a']/a]
    # x, y and A are divided by the magnetic seed amplitude for conditioning.
    if t1*rate<=10:raise ArithmeticError('first launch segment')
    z0=[c[r] for r in ('a','H','phi','u','mass')]+[1.,0.,0.]
    z=solve_ivp(rhs,[0,10],z0,method='DOP853',dense_output=True,
                rtol=1e-12,atol=1e-26,max_step=.05)
    if not z.success:raise ArithmeticError(z.message)
    return_time=brentq(lambda t:z.sol(t)[6],1e-4,10)
    tmin=brentq(lambda t:rhs(t,z.sol(t))[6],0,return_time)
    minimum=z.sol(tmin)[6]*seed
    impulse=z.sol(return_time)[7]*seed
    print(key,return_time,minimum,impulse)
    if not (0<return_time<10 and -1e-24<minimum<0 and -1e-23<impulse<0):
        raise ArithmeticError('startup')


if __name__=='__main__':
    data=json.loads((ROOT/'input.json').read_text())
    for key in data['inputs']:check(data,key)
