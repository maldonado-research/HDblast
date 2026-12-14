"""Two prespecified template alternatives with mesh error directions."""
import numpy as np
from scipy.special import ndtri

MODES=((0,False),(1,False),(1,True),(2,False),(2,True),(5,False),(5,True))

def train(pairs,n,shared):
    # Subtract the part of the difference parallel to changes of the
    # midpoint, using separate pulse coefficients only when shared=False.
    v,u=pairs['960']
    normal=v-u
    base=(v+u)/2
    if n:
        splits=1 if shared else 2
        keys=('480','960b','640','480b','640b')[:n]
        shifts=[(x+y)/2-base for x,y in (pairs[key] for key in keys)]
        for i,a in enumerate(np.split(normal,splits)):
            A=np.stack([np.split(row,splits)[i] for row in shifts],axis=1)
            q,s,_=np.linalg.svd(A,full_matrices=False)
            q=q[:,s>s[0]*1e-8]
            assert q.shape[1]>=1
            a-=q@(q.T@a)
            assert np.max(abs(q.T@a))<1e-15
    normal=normal/np.linalg.norm(normal)
    margin=normal@(v-base)
    assert margin>0
    return normal,base,margin

def run(w,readings,unit,case,R,p,m,values,gaps):
    rows=[]
    for j,gap in enumerate(gaps):
        def stack(data,flip):
            out=[]
            for i in [0,1]:
                delta=(2*i-1)*gap if flip else 0.
                out.append(unit(readings(w,data[i,j],delta)))
            return np.concatenate(out)/np.sqrt(2)
        pairs={key:(stack(data,False),stack(data,True)) for key,data in values.items()}
        filters=[train(pairs,*mode) for mode in MODES]
        for k,(normal,base,train_margin) in enumerate(filters):
            for key in (['1280c'] if '1280c' in pairs else ['1920','1440','1440b']):
                v,u=pairs[key]
                a,b=normal@(v-base),normal@(base-u)
                rows.append(dict(case=case,R=R,p=p,m=m,clock=w.CLOCK[j],removed=MODES[k][0],shared=int(MODES[k][1]),
                                 test_M=int(key[:4]),test_ratio=101 if key.endswith('c') else 102 if key.endswith('b') else 100,
                                 train_margin=train_margin,retained=train_margin/filters[0][2],
                                 same_margin=a,swapped_margin=b,worst_relative=min(a,b)/train_margin,
                                 both_correct=int(min(a,b)>0),
                                 snr95=ndtri(.95)/min(a,b) if min(a,b)>0 else 'NA'))
    return rows
