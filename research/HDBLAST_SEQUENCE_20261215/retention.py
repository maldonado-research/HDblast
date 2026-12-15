"""Exact derivative check and bounds on the later hypothetical conversion ratio."""
import csv
from itertools import product
from math import isclose, sqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'HDBLAST_CROSSING_20261215'
NU=(4/7)*10.75*(10.75/106.75)**(1/3)
LABELS=('case','stretch','drag','q0')


def check(ok,what):
    if not ok:
        raise ValueError(what)


def exact():
    # Polynomial identity by tensor-grid interpolation. Variables are independent
    # here. D=potential slope, B=primitive, F=gas force. Use 2*derivative to
    # keep integers. The coordinatewise degrees are at most 4,3,3,1,1,1,1.
    count=0
    for S,U,y,W,D,B,F in product(range(-2,3),range(-1,3),range(-1,3),
                                 (0,1),(0,1),(0,1),(0,1)):
        dy=2*W-U**2+S*F-2*y**2
        twice_du=-D-6*y*U-2*F
        T=4*W-S*D
        q=y*y+2*y*S*U+(y*y+U*U)*S*S-B
        dq2=(4*y*dy+4*dy*S*U+4*y*U*U+2*y*S*twice_du+
             (4*y*dy+2*U*twice_du)*S*S+4*(y*y+U*U)*S*U-2*S*T*U)
        rhs=2*y*(T+2*S*S*(2*W-2*U*U+S*F)-4*B)
        check(dq2+8*y*q==rhs,'general potential')
        count+=1
    print('Exact polynomial check',count,'integer tuples')


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def key(r):
    return tuple(r[k] for k in LABELS)


def main(write):
    exact()
    stars={key(r):r for r in rows(SOURCE/'crossings.csv') if float(r['drag'])==.3}
    bounds={(key(r),r['trial'],int(r['passages'])):r for r in rows(ROOT/'proof.csv')}
    out=[]
    for label,star in stars.items():
        w=float(star['hidden'])
        for n in (36,64):
            b=bounds[label,'upper',n]
            y=sqrt(w*(1+NU/float(b['flash_min'])))/float(b['a_min'])**2
            d=float(b['flash_max'])
            any_time=d*(1+y+y*y)
            epsilon=.01
            changed=d*(1+y/sqrt(1-epsilon)+y*y/(1-epsilon))
            visible=(NU+any_time)/(NU+.1)
            check(y<.009 and d<any_time<changed<.1 and visible<1,'future')
            out.append(dict(zip(LABELS,label)) | dict(
                zero=n+1, y_max=y, at_later_zeros=d, at_any_time=any_time,
                changed_after_zero=changed, sufficient_visible=visible))
    check(len(out)==80,'counts')
    for n in (37,65):
        group=[r for r in out if r['zero']==n]
        print('Zero',n,{k:max(r[k] for r in group) for k in list(group[0])[5:]})
    path=ROOT/'retention.csv'
    if write:
        with path.open('w',newline='') as f:
            writer=csv.DictWriter(f, fieldnames=list(out[0]),lineterminator='\n')
            writer.writeheader()
            for r in out:
                writer.writerow({k:v if isinstance(v,str) else format(v,'.14g')
                                 for k,v in r.items()})
    for a,b in zip(out,rows(path),strict=True):
        check(list(a)==list(b),'columns')
        for k,v in a.items():
            check(b[k]==v if isinstance(v,str) else isclose(float(b[k]),v,rel_tol=1e-11),k)

    # Compare the diagonal run against the independent bounds on all 840 rows.
    previous={}
    for r in rows(ROOT/'cycles.csv'):
        b=bounds[key(r),'weak',int(r['cycle'])]
        a,delta,f,v,k=(float(r[s]) for s in
                      ('a','delta_flash','gas_fraction','visible_fraction','K_next'))
        check(float(b['a_min'])<=a<=float(b['a_max']),'scale')
        check(float(b['flash_min'])<=delta<=float(b['flash_max']),'excess')
        check(k<=float(b['K_equal_next_max']) and f+v<=float(b['share_max']), 'gas')
        track=(key(r),r['lam'])
        check(previous.get(track,float(stars[key(r)]['delta_instant']))>delta,'ordering')
        previous[track]=delta
    check(len(previous)==120,'tracks')
    print('Verified 80 later limits and 840 cycle comparisons')


if __name__=='__main__':
    main('--write' in sys.argv)
