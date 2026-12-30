"""A variable absorption test using charge and an emitter impulse budget."""
from pathlib import Path
import csv
import sys

root=Path(__file__).resolve().parent
columns='run u L C Q pressure'.split()
metrics='run minimum_clock low_f high_f first_pass recycled bound ratio tol price optimum'.split()

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def write(path,header,data):
    with path.open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header)
        out.writerows(data)

def reduce_row(d,name):
    s3=float(d['s0'])**3
    return [name,float(d['u']),s3*float(d['J']),float(d['C']),s3*float(d['Bcharge']),s3*float(d['P'])]

def assess(rows,w):
    W,E=float(w['wallQ']),float(w['energy'])
    t=[d[1] for d in rows]
    c=min(d[3] for d in rows)
    assert t[0]==0 and t[-1]==.516 and c>2.769
    data=[]
    for i,(_,u,L,C,Q,P) in enumerate(rows):
        wt=(t[min(i+1,len(t)-1)]-t[max(i-1,0)])/2
        assert wt>0 and L>=0 and Q>=0 and P>=0
        data.append((wt*L/C,wt*Q,wt*P,wt*L))
    F=sum(z[3] for z in data)
    J=sum(z[2] for z in data)
    B=sum(z[1] for z in data)
    assert J>F and B>W
    # Conservatively bound simultaneous perturbations, retaining the same weights.
    def ratio(e):
        lo,hi=1-e,1+e
        first=24*hi*W+sum(max(0,x-24*lo*q) for x,q,_,_ in data)
        extra=(hi*J-lo*F)/(lo*c)
        return 2*(first+extra)/(lo*E)
    low,high=0.,.01
    assert ratio(low)<1<ratio(high)
    for _ in range(33):
        mid=.5*(low+high)
        if ratio(mid)<1:
            low=mid
        else:
            high=mid
    # Independent fractional allocation with the full measured charge budget.
    left=W
    optimum=0.
    for x,q,_,_ in sorted(data,key=lambda r:-r[0]/r[1] if r[1] else -float('inf')):
        if q>left:
            price=x/q
            optimum+=price*left
            break
        optimum+=x
        left-=q
    dual=lambda p:p*W+sum(max(0,x-p*q) for x,q,_,_ in data)
    assert abs(optimum-dual(price))<1e-12 and optimum<=dual(24)+1e-12
    assert 1-W/B>1-E*c/(2*J)
    return [c,1-W/B,1-E*c/(2*J),dual(24),(J-F)/c,ratio(0)*E/2,ratio(0),low,price,optimum]

def main():
    rebuild=len(sys.argv)>1
    if rebuild:
        assert len(sys.argv)==3
        tiny=[]
    else:
        tiny=[[d['run'],*[float(d[k]) for k in columns[1:]]] for d in read(root/'budgets.csv')]
        saved=read(root/'charge.csv')
    result=[]
    for w in read(root/'waves.csv'):
        name=w['run']
        if rebuild:
            full=[reduce_row(d,name) for d in read(Path(sys.argv[1])/(name+'.csv'))]
            assert len(full)==int(w['nodes'])
            tiny.extend(full[::int(w['cells'])//40])
            ref=assess(full,w)
        else:
            ref=[float(next(d for d in saved if d['run']==name)[k]) for k in metrics[1:]]
        reduced=[d for d in tiny if d[0]==name]
        assert len(reduced)==517
        now=assess(reduced,w)
        assert all(abs(x-y)<t for x,y,t in zip(ref,now,[1e-10,1e-5,1e-5,1e-6,1e-6,2e-6,.0002,.00002,.25,1e-6])),[name,ref,now]
        assert ref[6]<.952 and ref[7]>.001
        print(name,*[round(x,9) for x in ref])
        result.append([name,*ref])
    assert len(result)==9
    if rebuild:
        write(Path(sys.argv[2])/'budgets.csv',columns,tiny)
        write(Path(sys.argv[2])/'charge.csv',metrics,result)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
