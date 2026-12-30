"""Out-of-sample replay of the frozen two-duration score. Standard library."""
import csv
from math import isclose
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import odd,work

weights=(.575,1.,-.330,-.800)
vac=weights[0]*odd.vacuum(.15)+weights[2]*odd.vacuum(.20)


def combine(series,coeff):
    return work.add([{k:w*z for k,z in f.items()} for f,w in zip(series,coeff,strict=True)])


def cross(A,B):
    diff=combine([A,B],[1.,-1.])
    f=lambda d:odd.at(diff,d)
    # Locate the first observed sign change, not necessarily the first zero.
    x=0.
    for j in range(1,151):
        y=j/1000
        if f(x)*f(y)<0:
            break
        x=y
    else:
        return None
    left,right=x,y
    for _ in range(45):
        m=(x+y)*.5
        if f(x)*f(m)>0:
            x=m
        else:
            y=m
    assert abs(f(m))<1.e-9
    return dict(left=left,right=right,diffLeft=f(left),diffRight=f(right),d=m,S=odd.at(A,m))


def bounds(A):
    h=.16/512
    err=h*h*sum(k*k*abs(z) for k,z in A.items())/8
    values=[odd.at(A,i*h) for i in range(513)]
    return min(values)-err,max(values)+err


def compute(path):
    C=odd.curves(path/'odd_gram.csv')
    L=work.curves(path/'work_modes.csv')
    out,roots=[],[]
    cases={}
    for r in odd.read(path/'states.csv'):
        run=r['run']
        tag,case=run.split('_')
        free=float(r['free'])
        assert free>8.
        responses=[f[run,t] for t in (.15,.20) for f in (C,L)]
        A=combine(responses,weights)
        low,high=bounds(A)
        row=dict(run=run,free=free)
        row.update(zip(('C15','L15','C20','L20'),(odd.at(x,0.) for x in responses)))
        row.update(S0=odd.at(A,0.),low=low,high=high,z28=abs(C[run,.20][28]))
        out.append(row)
        D=combine([A,{0:vac}],[8/free,1-8/free])
        cases.setdefault(tag,{})[case]=(A,D)
    for tag,x in cases.items():
        assert set(x)=={'offset','centered','control'}
        for i,label in enumerate(('raw','equal8')):
            for left,right in (('offset','centered'),('offset','control'),('centered','control')):
                r=cross(x[left][i],x[right][i])
                if r:
                    roots.append(dict(grid=tag,case=label,A=left,B=right,**r))
                if (left,right)==('offset','centered') and not i:
                    assert r and abs(r['diffLeft'])>1.e-7 and abs(r['diffRight'])>1.e-7
            for name in x:
                r=cross(x[name][i],{0:vac})
                if r:
                    roots.append(dict(grid=tag,case=label,A=name,B='vacuum',**r))
    return out,roots


def gaps(path):
    # Keep the common unknown delay. Evaluate the score contrast before bounding it.
    C=odd.curves(path/'odd_gram.csv')
    L=work.curves(path/'work_modes.csv')
    D={}
    for r in odd.read(path/'states.csv'):
        run=r['run']
        tag,name=run.split('_')
        A=combine([f[run,t] for t in (.15,.20) for f in (C,L)],weights)
        h=8/float(r['free'])
        D.setdefault(tag,{})[name]=combine([A,{0:vac}],[h,1-h])
    for tag,curves in D.items():
        a,b=curves['offset'],curves['control']
        low,high=bounds(combine([a,b],[1.,-1.]))
        deriv=sum(abs(k*z) for k,z in b.items())
        assert low>.117
        yield dict(grid=tag,low=low,high=high,slope=deriv,tolerance=low/deriv)


def main():
    for file,data in zip(('score.csv','crossings.csv','gap.csv'),(*compute(here),list(gaps(here)))):
        dest=here/file
        if sys.argv[1:]==['--write']:
            with dest.open('w') as f:
                w=csv.DictWriter(f,data[0],lineterminator='\n')
                w.writeheader()
                w.writerows(data)
        for a,b in zip(data,odd.read(dest),strict=True):
            assert a.keys()==b.keys()
            for k,v in a.items():
                if isinstance(v,str):
                    assert v==b[k]
                else:
                    assert isclose(v,float(b[k]),rel_tol=1.e-9,abs_tol=1.e-9),(k,v,b[k])
        print(len(data),file)
    print('Free vacuum',vac)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
