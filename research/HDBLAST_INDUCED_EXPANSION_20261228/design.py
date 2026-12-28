"""Find candidate maximin readouts. Use certificate.py to check the candidates independently."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize,root
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certificate import cases,errors,solutions,fine_solutions


def search(data):
    data=[(np.array(d,float),np.array(C,float)) for d,C in data]
    def values(w):
        return np.array([w@d/np.sqrt(w@C@w) for d,C in data])
    # Use the affine chart w[1] = -1 for candidate discovery only.
    result=minimize(lambda x:-x[3],[-.5,-1,0,1],method='SLSQP',tol=1.e-12,
                    constraints=[{'type':'eq','fun':lambda x:x[1]+1.},
                                 {'type':'ineq','fun':lambda x:values(x[:3])-x[3]}])
    active=np.flatnonzero(abs(values(result.x[:3])-result.x[3])<1.e-6)
    def system(x):
        w,t,mul=x[:3],x[3],x[4:]
        residual=sum(a*(d-t*C@w/np.sqrt(w@C@w))
                     for a,(d,C) in zip(mul,[data[i] for i in active]))
        return [w[1]+1.,*residual[[0,2]],*(values(w)[active]-t),sum(mul)-1]
    sol=root(system,[*result.x,*np.ones(len(active))/len(active)],tol=1.e-12)
    assert np.max(np.abs(system(sol.x)))<1.e-8
    assert min(values(sol.x[:3]))>sol.x[3]-1.e-8 and min(sol.x[4:])>=0
    print('weights, objective, multipliers',sol.x.tolist(),'active indices',active)
    print('contrasts',values(sol.x[:3]))


if __name__=='__main__':
    data=list(cases(320,True))
    search(data[:3])
    for cells,settings in [(320,solutions),(640,fine_solutions)]:
        data=list(cases(cells,True))
        for ppm,*unused in settings:
            print(cells,'cells',ppm,'ppm')
            search(list(errors(data,ppm,cells)))
