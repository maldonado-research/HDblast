"""Reconstruct trace from six echo pairs with no third-party packages."""
from pathlib import Path
from itertools import groupby
import csv
import math
import sys

root = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Keep assertions enabled")


def slope_weights(nodes):
    # Derivatives at zero of the Lagrange polynomials. No least squares.
    w = []
    for i, t in enumerate(nodes):
        others = [s for j, s in enumerate(nodes) if i != j]
        w.append(-math.prod(s/(s-t) for s in others)*math.fsum(1/s for s in others))
    for k in range(len(nodes)):
        assert abs(math.fsum(v*t**k for t,v in zip(nodes,w))-(k==1)) < 1e-10
    return w


def fit(nodes, delta, factor, eps=0.):
    # Allow each recorded send and receive time to move by <= eps.
    # Compare the perturbed reference at the perturbed midpoint.
    weights = slope_weights(nodes)
    terms, errors = [], []
    for i,(t,d,w) in enumerate(zip(nodes,delta,weights)):
        c = factor*w/t**2
        assert t > eps
        # Each summand of the reciprocal sum in w is positive. Every
        # Lagrange product keeps its sign under separated timing intervals.
        others = [s for j,s in enumerate(nodes) if i!=j]
        assert min(abs(s-t) for s in others)>2*eps
        if eps:
            up = (t/(t-eps))**2*max(s/(s-eps) for s in others)
            down = (t/(t+eps))**2*min(s/(s+eps) for s in others)
            for s in others:
                a = abs(s-t)
                up *= (1+eps/s)*a/(a-2*eps)
                down *= (1-eps/s)*a/(a+2*eps)
            errors.append(abs(c)*(up*eps+max(up-1,1-down)*abs(d)))
        terms.append(c*d)
    return math.fsum(terms),math.fsum(errors)


def table(name):
    with (root/(name+'.csv')).open() as stream:
        rows=list(csv.DictReader(stream))
    def key(x):return x['grid'],float(x['R']),x['comparison']
    ans={}
    for k,g in groupby(rows,key):
        group=list(g)
        assert len(group)==6 and k not in ans
        r=group[0]
        def col(label):return [float(x[label]) for x in group]
        A,C,P,L=[float(r[x]) for x in ['A','C','P','L']]
        assert abs(A-3*C+6*P-4-2*L)<1e-12
        assert col('i')==list(range(6))
        for v,w,w2,t,t2,h,h2 in zip(*map(col,['v','w','w2','T','T2','h','h2'])):
            assert 0<min(w,w2)<=max(w,w2)<v
            assert max(abs(v-t-h),abs(w-t+h),abs(v-t2-h2),abs(w2-t2+h2))<1e-15
        def sub(x,y):
            return [a-b for a,b in zip(col(x),col(y))]
        d1,d2=sub('h','h0'),sub('h2','h02')
        T,U=col('T'),col('T2')
        def pair(eps=0.,start=0):
            x,f=fit(T[start:],d1[start:],-12,eps)
            y,g=fit(U[start:],d2[start:],-12,eps)
            return 4*x/3,2*(y-x),11*x/3-3*y+3*P-2,11*f/3+3*g
        aa,cc,ll,cost=pair(1.e-13)
        angle,_=fit(U,sub('theta','th0'),12*k[1]*math.sqrt(2))
        raw=[-44*d/t**3+36*e/u**3+3*P-2 for d,e,t,u in zip(d1,d2,T,U)]
        assert abs(aa-3*cc+6*P-4-2*ll)<1e-10
        ans[k]=dict(grid=k[0],R=k[1],comparison=k[2],A=A,C=C,P=P,L=L,
                    Afit=aa,Cfit=cc,Lfit=ll,error=ll-L,angular=angle,
                    mismatch=angle-aa-cc,rawFirst=raw[0],rawLast=raw[-1],
                    five=pair(start=1)[2],noise=cost)
    if name.endswith('_massive'):
        assert len(ans)==6 and all(k[-1]=='massive' for k in ans)
        return ans
    assert len(ans)==(6 if '_' in name else 18)
    for k,v in ans.items():
        base=ans[k[:2]+('wave',)]
        assert abs(v['A']+v['C']-base['A']-base['C'])<1e-12
        ratio={'wave':1,'zero':0,'negative':-1}[k[-1]]
        assert abs(v['L']-base['L']*ratio)<1e-12
    return ans


def main():
    main=table('resolved')
    tests=[table(n) for n in ('disabled','offset')]
    rows=[dict(case=c,**v) for c,b in zip(('centered','disabled','offset'),[main]+tests)
          for v in b.values()]
    for case in ('centered','disabled','offset'):
        for grid in ('pilot','mesh'):
            b=[r for r in rows if r['case']==case and r['grid']==grid]
            z=[r for r in b if r['comparison']=='zero']
            a=[r for r in b if r['comparison']=='wave']
            print(case,grid,'error/zero/angular/5nodes/timing/relative',
                *(format(x,'.5g') for x in [max(abs(r['error']) for r in b),
                max(abs(r['error']) for r in z),max(abs(r['mismatch']) for r in b),
                max(abs(r['five']-r['Lfit']) for r in b),max(r['noise'] for r in b),
                max(abs(r['error']/r['L']) for r in a)]))
    for tag in ['fit3','repeat','short']:
        b=table(tag)
        print('compare',tag,*[max(abs(b[k]['Lfit']-main[k]['Lfit']) for k in main if k[0]==g)
                             for g in ('pilot','mesh')])
    print('positive min',min(r['Lfit'] for r in rows if r['L']>0),
          'negative max',max(r['Lfit'] for r in rows if r['L']<0))
    print('wrong sign raw',sum(r['rawLast']<0 and r['L']>0 for r in rows))
    assert all(r['rawLast']<0 for r in rows if r['L']>0)
    for r in rows:
        if r['R'] != 4.125:
            assert abs(r['error']) < (0.00011 if r['grid']=='pilot' else .000016)
        else:
            assert .0003<abs(r['error'])<.00124
        assert r['noise'] < .000114
        if r['L']:
            assert r['Lfit']*r['L']>0
    for case in ('centered','disabled','offset'):
        full=table('centered_full') if case=='centered' else tests[int(case=='offset')]
        for label in ('fine','half','early','short'):
            val=table(case+'_'+label)
            diff=max(abs(v['Lfit']-full[k]['Lfit']) for k,v in val.items())
            print(case,label,'max shift',format(diff,'.5g'),'max errors and timing bound',
                  *(format(max(abs(v['error']) for k,v in val.items() if k[0]==g),'.5g')
                    for g in ('pilot','mesh')),format(max(v['noise'] for v in val.values()),'.5g'))
    extra=[]
    for name,b in zip(('centered','disabled','offset'),[main]+tests):
        mass=table(name+'_massive')
        for k,v in mass.items():
            ref=b[k[:2]+('wave',)]
            assert abs(v['L']+.2*ref['L'])<1.e-12
            assert abs(v['A']-ref['A']+.6*ref['L'])<1.e-12
            extra.append(dict(case=name,**v))
            if v['Lfit']>0:
                print('FALSE POSITIVE', name,k,v['L'],v['Lfit'])
    positive=[x for x in extra if x['Lfit']>0]
    assert [(x['case'],x['grid'],x['R']) for x in positive]==[('disabled','pilot',4.125)]
    spreads=[]
    for b in [main]+tests:
        for k in b:
            err=[v['error'] for j,v in b.items() if k[:2]==j[:2]]
            spreads.append(max(err)-min(err))
    print('Largest bias spread within a matched triple',max(spreads))
    assert max(spreads)<2.4e-6
    for filename,entries in [('inference.csv',rows),('massive.csv',extra)]:
        output(root/filename,entries)


def output(path,rows):

    if sys.argv[1:]==['--write']:
        with path.open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with path.open() as f:
        for old,new in zip(csv.DictReader(f),rows,strict=True):
            for k,v in new.items():
                if isinstance(v,str):assert old[k]==v
                else:assert abs(float(old[k])-v)<1e-10


if __name__=='__main__':
    main()
