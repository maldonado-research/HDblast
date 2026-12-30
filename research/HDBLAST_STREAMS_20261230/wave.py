"""Reduce all nine scalar replays. Python 3.12 standard library only."""
from pathlib import Path
from math import sqrt
import csv
import sys

def save(dest,fields,rows):
    with dest.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        for row in rows:
            w.writerow([format(x,'.14g') if isinstance(x,float) else x for x in row])


def summarize(src,dest):
    traces,early,summary=[],[],[]
    for grid,n in [('pilot',320),('mesh',640),('fine',1280)]:
        step=.04/n
        for drive in ['disabled','centered','offset']:
            run=grid+'_'+drive
            with (src/(run+'.csv')).open() as f:
                data=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
            assert len(data)==516*(n//40)+1
            integrals=[0.]*10
            strengths=[]
            for i,d in enumerate(data):
                t,s,C,R,J,P,j,p=map(d.get,('u','s0','C','R','J','P','j','normalstress'))
                L=s**3*J
                B=s**3*(J-P)
                W=R**3*(p+j)/2
                A=C*C*W
                assert abs(L-d['L']+d['back'])<1e-13
                assert min(L,W)>=0 and abs(t-i*step)<1e-14
                if i%(n//80)==0:
                    traces.append((run,t,d['tau'],L,W,R,s,d['y'],d['m'],d['flux']))
                if i and i<=n//4 and drive=='disabled':
                    early.append((grid,t,L,B,A,C,C*C*R**3*d['inc2']/4))
                q=[sqrt(L),sqrt(W),L,s**3*P,R**3*p,s**3*d['Bcharge'],
                   R**3*d['torque'],C*sqrt(W),R**3*j,max(0,L-A)]
                if i:
                    dt=d['tau']-data[i-1]['tau']
                    assert dt>0
                    for m,val in enumerate(q):
                        integrals[m]+=.5*(old[m]+val)*(dt if m in (1,4,6,8) else step)
                strengths.append(sqrt(L))
                old=q
            X,Y,fresh,impulse,load,charge,wallQ,Yclock,jint,loss=integrals
            assert abs(jint*2-d['flux'])<1e-6
            assert abs(charge+s**3*d['Qs'])<1e-7
            # Optimize the dual bound on the trapezoidal quadrature measure.
            pairs=sorted((x,step/2 if m in (0,len(data)-1) else step)
                         for m,x in enumerate(strengths))
            gap=X-Y
            used=cost=0.
            for x,du in pairs:
                if used+x*du>=gap:
                    cost+=x*(gap-used)
                    break
                used+=x*du
                cost+=x*x*du
            dual=x*gap-sum(a*max(0,x-a)*du for a,du in pairs)
            assert abs(cost-dual)<1e-13 and 0<cost<loss
            summary.append((run,n,len(data),X,Y,Y/X,Yclock/X,fresh,impulse,load,charge,
                            wallQ,s,d['y'],R,d['tau'],d['m'],d['flux'],-d['work'],d['rho']*R**3,x,cost,loss))
    save(dest/'signals.csv','run u tau L W R s y m flux',traces)
    save(dest/'opening.csv','grid u L B A C incident',early)
    save(dest/'waves.csv','run cells nodes X Y ratio clock fresh impulse loadR freshQ wallQ s y R tau m energy wallWork stored threshold floor loss',summary)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    summarize(Path(sys.argv[1]),Path(sys.argv[2]))
