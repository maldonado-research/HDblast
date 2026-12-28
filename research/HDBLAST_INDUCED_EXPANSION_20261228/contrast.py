"""Best linear contrasts of the three readouts, including covariance between them."""
import math
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit import g,pairs,read,ref,hi,dot,same

names=('shape','k','m')
scale=(1.,300.,1.)
def product(a,b):
    return math.fsum(x*y for x,y in zip(a,b,strict=True))


def solve(C,d):
    # Cholesky factorization, then forward and backward substitution.
    n=len(d)
    L=[[0.]*n for _ in d]
    y=[0.]*n
    x=[0.]*n
    for i in range(n):
        for j in range(i+1):
            v=C[i][j]-product(L[i][:j],L[j][:j])
            L[i][j]=math.sqrt(v) if i==j else v/L[j][j]
        assert L[i][i]>0
        y[i]=(d[i]-product(L[i],y))/L[i][i]
    for i in reversed(range(n)):
        x[i]=(y[i]-product([row[i] for row in L],x))/L[i][i]
    for r,v in zip(C,d):
        same(product(r,x),v)
    return x


def contrast(C,d,x):
    return product(d,x)/math.sqrt(product(x,[product(row,x) for row in C]))


def tests():
    train={}
    moments=read('joint')
    assert len(moments)==4
    for key in (ref,hi):
        for row in moments:
            if row['cells']!=key[0]:
                continue
            r=row['threshold_factor']
            fit,=[v for v in read('retune') if v['cells']==key[0] and v['threshold_factor']==r]
            extra=[v for v in read('readout') if v['cells']==key[0] and v['threshold_factor']==r]
            mean_b=[fit['shape'],300*fit['k375'],fit['m375']]
            widths=[fit['sd'],300*extra[0]['sd_B'],extra[1]['sd_B']]
            m='pkm'
            B=[[row[m[min(i,j)]+m[max(i,j)]] for j in range(3)] for i in range(3)]
            for j in range(3):
                same(widths[j],math.sqrt(B[j][j]))
            solve(B,mean_b)
            d=[w*pairs[key,name]['A']-b for w,name,b in zip(scale,names,mean_b)]
            a=[[w*t for t in g[key,'A',name]] for w,name in zip(scale,names)]
            C=[[dot(u,v)+q for v,q in zip(a,b)] for u,b in zip(a,B)]
            x=solve(C,d)
            value=contrast(C,d,x)
            same(value,math.sqrt(product(d,x)))
            if key==ref:
                train[r]=[v/max(map(abs,x)) for v in x]
            values=[contrast(C,d,z) for z in train.values()]
            print(key[0],r,'best',value,'frozen weights',train[r],'frozen projections',values)
            # A diagonal approximation can understate or overstate the contrast.
            print('diagonal',math.sqrt(sum(v*v/C[j][j] for j,v in enumerate(d))))


def transfer():
    from certificate import w
    v=list(map(float,w))
    a=[w*pairs[ref,n]['A'] for w,n in zip(scale,names)]
    avg=product(a,v)
    G=[[t*w for t in g[ref,'A',n]] for n,w in zip(names,scale)]
    grad=[product(r,v) for r in zip(*G,strict=True)]
    data=read('transfer')
    assert len(data)==len(set(r['threshold_factor'] for r in data))==12
    extra=read('expanded')+read('fine')+read('active')
    assert len(extra)==17
    for r in data+read('fine')+read('active'):
        mat,=[m for m in extra if m['threshold_factor']==r['threshold_factor'] and m['cells']==r['cells']]
        labels='pkm'
        B=[[mat[labels[min(i,j)]+labels[max(i,j)]] for j in range(3)] for i in range(3)]
        same(math.sqrt(product(v,[product(a,v) for a in B])),r['sd'])
        same(product(v,[r['shape'],300*r['k375'],r['m375']]),r['score'])
        if r['cells']!=320:
            continue
        value=(avg-r['score'])/math.sqrt(dot(grad,grad)+r['sd']**2)
        print('B setting',r['threshold_factor'],'frozen contrast',value)
    alt=read('cutoff')
    assert len(alt)==4
    for r in alt:
        f='retune' if r['source']=='B' else 'common'
        u,=[u for u in read(f) if u['cells']==320 and u['threshold_factor']==r['threshold_factor']]
        assert abs(r['sd']/u['sd']-1)<.01 and abs(r['shape']-u['shape'])<.0002
    for b,a in zip(alt[:2],alt[2:]):
        print('256 levels',b['threshold_factor'],'common ratio',
              abs(a['shape']-b['shape'])/math.hypot(a['sd'],b['sd']))


if __name__=='__main__':
    tests()
    transfer()
