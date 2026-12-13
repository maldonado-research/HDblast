"""Rational bounds from whole-window coefficients. No numerical rays enter this proof."""
from collections import defaultdict
from fractions import Fraction as F
from math import floor, ceil
from pathlib import Path
from runpy import run_path
import csv

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
here=Path(__file__).resolve().parent
solver=run_path(str(here/'partial.py'))
table=solver['table']
labels={-1000:'fixed',-316:'negative',-300:'negative',0:'matched',299:'positive',310:'positive',1000:'free'}
order=['fixed','negative','matched','positive','free']
fine=[(i,i+10) for i in range(100,420,10)]
wide=[(i,i+50) for i in range(100,380,10)]
windows=fine+wide+[(324,326)]


def bounds(row):
    start,stop=[F(row[x])*100 for x in ('s0','s1')]
    assert (start,stop) in windows
    # Python's shortest decimal repr of a0 round trips to this binary64 input.
    a0=F(float(row['a0']))
    assert F('4.699')<a0<F('4.7')
    ell=(stop-start)/(100*a0)
    assert 0<ell<F('.12')
    def pair(tag):
        return tuple(F(row[tag+'_'+k]) for k in ('min','max'))
    amin,amax=pair('A')
    assert 0<amin<=amax<F('.034')
    m,M=pair('M')
    a,b=pair('a')
    c,d=pair('B')
    q,Q=pair('Q')
    assert F('9.4')<m<=M<F('9.5') and F('4.56')<a<=b<F('4.65')
    assert 1<c<=d<F('1.03') and -2<q<=Q<0
    assert 6*m>b*b   # Q remains negative at every greater inward depth
    assert 1/F('4.56')+F('1.03')/100 < F('.24')
    assert 1-F('9.5')*F('.24')**4 > 0  # f/r² throughout the comparison strip
    k=10
    # The constructed lower path stays in y < .00055.
    assert amax*ell**2/(8*(1-(k+amax**2)*ell**2/24)**2)<F('.00055')
    lower=amin**2*ell**3/24*(1-3*(k+amin**2)*ell**2/20)
    upper=amax**2*ell**3/24/(1-amax**2*ell**2/80)
    general=amax**2*ell**3/24*(1+3*ell**2/(5*(4-ell**2)))
    assert 0<lower<upper<general and ell+general<1
    return (int(start),int(stop)),(lower,upper,ell,amin,amax)


def primitive_variance(slopes,ell):
    """Integrate F and F² exactly for F(0)=0 with piecewise constant slope."""
    width=ell/len(slopes)
    one=two=x=F(0)
    for slope in slopes:
        y=x+width*slope
        one+=width*(x+y)/2
        two+=width*(x*x+x*y+y*y)/3
        x=y
    return ell*two-one**2


def sharpen(v,w):
    start,stop=w
    lo,hi,ell,amin,amax=v[w]
    pieces=[v[i,i+10] for i in range(start,stop,10)] if w in wide else [v[w]]
    assert all(p[2]*len(pieces)==ell for p in pieces)
    depth=amax*ell**2/(8*(1-2*amax*ell))
    assert 0<depth<min(amin,F('.00005'))
    floor_slopes=[max(p[3],amin)-depth for p in pieces]
    ceiling_slopes=[min(p[4],amax) for p in pieces]
    assert all(0<x<y<=amax for x,y in zip(floor_slopes,ceiling_slopes))
    low=primitive_variance(floor_slopes,ell)
    high=primitive_variance(ceiling_slopes,ell)
    assert 0<low<high<=amax**2*ell**4/12
    low=low/(2*ell+low/(2*ell))
    high=high/(2*ell*(1-(amax*ell)**2/12))
    # Independent comparison with a constant curvature at each extreme.
    assert max(lo,low)<=min(hi,high)
    return max(lo,low),min(hi,high)


def read():
    data=defaultdict(dict)
    for r in csv.DictReader((here/'windows.csv').open()):
        key=(r['case'],F(r['R_min'])*1000,F(r['R_max'])*1000,int(r['refinement']))
        w,answer=bounds(r)
        assert w not in data[key]
        data[key][w]=answer
    cases={f'{j}-{n}' for j in (0,1) for n in (8192,16384)}
    assert set(data)=={(case,l,h,level) for case in cases for l,h in solver['ranges'] for level in (1,2)}
    assert all(set(v)==set(windows) for v in data.values())
    # Before the first delayed return each history is independent of R.
    for (case,l,h,level),v in data.items():
        for w in windows:
            if w[1]<200:  # the tube touching 2 can extend just beyond the echo
                assert v[w]==data[case,0,0,level][w]
    return {key:{w:sharpen(v,w) for w in windows} for key,v in data.items()}


def pair_hull(g):
    return min(x for x,y in g),max(y for x,y in g)


def write_bounds(row,name,pair):
    # 1 femtoradian expressed as a decimal fraction of a nanoradian
    for label,n in [('min',floor(pair[0]*10**15)),('max',ceil(pair[1]*10**15))]:
        assert n>0
        row[name+'_'+label+'_nrad']=f'{n//10**6}.{n%10**6:06}'


def evaluate(data):
    output=[]
    separate=[]
    for start,end in windows:
        gaps=[]
        for label in order:
            obs=[]
            split=[]
            deficit=[]
            for (_,l,_,_),entries in data.items():
                if labels[l]!=label:
                    continue
                direct=entries[start,end]
                obs.append(direct)
                if (start,end) in wide:
                    parts=[entries[i,i+10] for i in range(start,end,10)]
                    via=(sum(a for a,b in parts),sum(b for a,b in parts))
                    diff=(direct[0]-via[1],direct[1]-via[0])
                    assert diff[0]>0
                    split.append(via)
                    deficit.append(diff)
            r=dict(s0=start/100,s1=end/100,channel=label)
            write_bounds(r,'gain',pair_hull(obs))
            if split:
                write_bounds(r,'via',pair_hull(split))
                write_bounds(r,'gap',pair_hull(deficit))
                gaps.append(pair_hull(deficit))
            output.append(r)
        if gaps and all(u<v for (_,u),(v,_) in zip(gaps,gaps[1:])):
            separate.append(start)
    assert len(output)==305
    table('reach.csv',sorted(output,key=lambda r: -round(100*(r['s1']-r['s0']))))
    print('All',len(wide),'five-part comparisons have strictly positive gaps for every case.')
    assert separate==list(range(280,380,10))
    print('Five distinct gap ranges for starts (hundredths of s):',separate)


def paired(data):
    """Same background, comparing two windows in the same order for every record."""
    def gap(v,start):
        lo,hi=v[start,start+50]
        pieces=[v[j,j+10] for j in range(start,start+50,10)]
        return lo-sum(b for a,b in pieces),hi-sum(a for a,b in pieces)
    out=[]
    groups=[]
    for label in order:
        diffs=[]
        for (_,l,_,_),v in data.items():
            if labels[l]!=label:
                continue
            late=gap(v,370)
            early=gap(v,150)
            diffs.append((late[0]-early[1],late[1]-early[0]))
        x,y=pair_hull(diffs)
        groups.append((x,y))
        a,b=floor(x*10**15),ceil(y*10**15)
        out.append(dict(channel=label,change_min_nrad=f'{a/10**6:.6f}',
                        change_max_nrad=f'{b/10**6:.6f}'))
        assert F(out[-1]['change_min_nrad'])<=x*10**9<=y*10**9<=F(out[-1]['change_max_nrad'])
    # Allow +/-1.64 nrad total error for classification and +/-0.72 for a nonzero test.
    assert all(v-u>F('3.28e-9') for (_,u),(v,_) in zip(groups,groups[1:]))
    assert groups[0][1]<-F('.72e-9') and groups[1][0]>F('.72e-9')
    assert groups[3][0]-groups[1][1]>F('8.96e-9')
    table('change.csv',out)
    print('Verified separation of paired changes and error allowances.')


if __name__=='__main__':
    data=read()
    evaluate(data)
    paired(data)
