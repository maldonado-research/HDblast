"""Distance to an ensemble uniform at fixed free energy and number, even with angular projection."""
import csv
from collections import defaultdict, Counter
from pathlib import Path
from math import sqrt, fsum, cos, asin



def multiplicities(M,cap):
    # Include the scalar, three traces, four vector contractions,
    # and one independent invariant pair for each level n>=4.
    degrees = [(1,1)] + [(s,3*s) for s in (2,3,4)] + [(k+2,4+3*k) for k in range(4)]
    degrees.extend((2,2*n) for n in range(4,M+1))
    dp=Counter({(0,0):1})
    for j,w in degrees:
        old=dp
        dp=Counter()
        for (n,e),v in old.items():
            for k in range((cap-n)//j+1):
                if e+w*k<=3*cap:
                    dp[n+j*k,e+w*k]+=v
    assert dp[4,8]==3 and dp[2,4]==1
    return dp


def states(root,cap):
    out=defaultdict(lambda:defaultdict(list))
    for r in csv.DictReader((root/'HDBLAST_BLOCKS_20261229'/'weights.csv').open()):
        x,b,c=map(int,(r['t1'],r['t2'],r['t3']))
        if x+b+c<=cap:
            assert x%2==b%2==c%2==0 and float(r['p'])>=0
            out[r['run'],r['stage']][x+b+c,x+2*b+3*c].append(float(r['p']))
    assert len(out)==12
    for v in out.values():
        assert sum(map(len,v.values()))==(cap//2+1)*(cap//2+2)*(cap//2+3)//6
    return out


def run(study,cap=60):
    root=study.parent
    free=states(root,cap)
    rows=list(csv.DictReader((study/'clock.csv').open()))
    floors={3:.00861,4:.00739,5:.00392,6:.000816}
    for M in [3,4,5,6]:
        ranks=multiplicities(M,cap)
        sep={}
        for key,blocks in free.items():
            pieces=[]
            for b,p in blocks.items():
                assert len(p)<=ranks[b]
                loss=fsum(p)-fsum(map(sqrt,p))**2/ranks[b]
                assert loss>=-1.e-13
                pieces.append(loss)
            miss=fsum(pieces)
            assert 0<miss<1
            sep[key]=asin(sqrt(miss))
        print('M',M,'min free angle',min(sep.values()))
        for theta in (.001,.005,.015,.030):
            out=[]
            for r in rows:
                if int(r['M'])!=M or float(r['area'])!=.005:
                    continue
                angle=sep[r['run'],r['stage']]
                def distance(time):
                    rem=max(0,angle-theta*float(r['rms_'+time]))
                    return 1-cos(rem)
                out.append((distance('now'),distance('all')))
            assert len(out)==36
            if theta==.005:
                assert min(v[1] for v in out)>floors[M]
            if theta==.015 and M==4:
                assert min(v[0] for v in out)>.01035 and max(v[1] for v in out)==0
            print(theta,*[(round(min(seq),10),sum(x>0 for x in seq)) for seq in zip(*out)])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    run(Path(__file__).resolve().parent)
