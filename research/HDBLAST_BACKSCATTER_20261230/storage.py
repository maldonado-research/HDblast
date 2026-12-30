"""Bound surface work with or without the measured flux history."""
from pathlib import Path
import csv
import math
import sys

root=Path(__file__).resolve().parent

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def assess(wave,rows):
    R0=2.
    R,Q,U=[float(wave[k]) for k in ['R','energy','stored']]
    a=R0/R
    ratio=a*Q/U
    assert ratio>1.19
    tol=(math.sqrt(ratio)-1)/(math.sqrt(ratio)+1)
    assert tol>.044
    endpoint=math.log(Q/U)/(3*math.log(R/R0))
    x=[float(d['R']) for d in rows]
    t=[float(d['tau']) for d in rows]
    assert x[0]==R0 and abs(x[-1]-R)<1e-11
    assert all(i<j for i,j in zip(x,x[1:])) and all(i<j for i,j in zip(t,t[1:]))
    # Positive trapezoidal weights in proper time. Combine each node's two halves.
    dq=[r**3*float(d['j'])*(t[min(i+1,len(t)-1)]-t[max(0,i-1)])
        for i,(r,d) in enumerate(zip(x,rows))]
    assert abs(sum(dq)-Q)<2e-6
    loss=sum(max(0,-z) for z in dq)
    z=[r/x[-1] for r in x]
    def balance(w):
        return sum(h**(3*w)*b for h,b in zip(z,dq))
    rad=balance(1/3)
    low,high=1/3,1.
    assert rad>U>balance(high)
    for _ in range(49):
        mid=.5*(low+high)
        if balance(mid)>U:
            low=mid
        else:
            high=mid
    crit=.5*(low+high)
    assert abs(balance(crit)-U)<1e-13
    cumulative=0.
    for h,b in zip(z,dq):
        cumulative+=b*h**(3*crit)
        assert cumulative>=0
    assert .39<endpoint<.44 and .53<crit<.55 and loss>(a*Q-U)/(1-a)
    return [a*Q,ratio,tol,endpoint,(a*Q-U)/(1-a),sum(dq),loss,rad,crit]

def main():
    waves=read(root/'waves.csv')
    tiny=read(root/'targets.csv')
    header='run lower ratio tolerance endpoint_w min_outward quadrature outward radiation history_w'.split()
    saved=[]
    if len(sys.argv)==1:
        saved=read(root/'storage.csv')
    else:
        assert len(sys.argv)==3
    out=[]
    for wave in waves:
        name=wave['run']
        rows=[d for d in tiny if d['run']==name]
        assert len(rows)==517
        a=assess(wave,rows)
        if saved:
            r=next(d for d in saved if d['run']==name)
            b=[float(r[k]) for k in header[1:]]
        else:
            full=read(Path(sys.argv[1])/(name+'.csv'))
            assert len(full)==int(wave['nodes'])
            b=assess(wave,full)
        gaps=[abs(i-j) for i,j in zip(a,b)]
        assert max(gaps[:5])<1e-11 and max(gaps[5:8])<4e-6 and gaps[8]<.0001, gaps
        print(name,*[round(x,9) for x in b])
        out.append([name,*[format(x,'.14g') for x in b]])
    assert len(out)==9
    if not saved:
        with (Path(sys.argv[2])/'storage.csv').open('w',newline='') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(header)
            writer.writerows(out)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
