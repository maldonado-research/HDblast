"""Rational sufficient conditions for opposite outcomes at one common delay."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

A,D=Q('.01272'),Q('.0012')
bounds=[('.0011241','.0011242','.01732','.01734'),('.0011237','.0011238','.01616','.01619')]


def require(ok):
    if not ok: raise ArithmeticError('Split certificate failed')


def V(x):
    return A*(x/D)**2*(3-2*x/D)


def prove():
    # Temporary first-exit box on the first ascent. No incoming pulse.
    T,h,U,R=Q('.1'),Q('.04'),Q('.01734'),Q('.02')
    b2=Q('.02')
    x=Q('.0011237')*10**6
    require(95**10 < b2**5*(x*x+Q('.01'))*(1+(x/69)**2)**10)
    require(Q('.124')**4<Q('.00024') and 1000*Q('.124')**3>3*h)
    require((A+U*U/2+Q('.00026'))*(Q('4.70')/Q('4.5'))**6<R)
    require(2*Q('4.7')**4*(1+R+h)*b2*U**2<Q('.05'))
    require(20/Q('4.5')**4+(1+R)*6*R+b2*U**2<Q('.2'))
    require(Q('9.46')+T*Q('.05')<10 and Q('4.69')*(1-h*T)>Q('4.5'))
    require(Q('-.014')-T*Q('.2')>-h and Q('-.013')+T/Q('4.5')**2<0)
    # Upper bound on w=r^(1/4). Use exp(hT) <= 1/(1-hT).
    require(Q('.127')**4>Q('.00026'))
    w=(Q('.127')+250*U*(D-Q('.0011237')))/(1-h*T)
    require(w<Q('.129'))
    x0,_,v0,_=map(Q,bounds[0])
    cost=(b2+1000*Q('.129')**3)*U*(D-x0)
    gain=V(x0)+v0**2/2-A
    require(gain>Q('.00000376') and cost<Q('.00000286'))
    require(2*(gain-cost)>Q('.0013')**2 and D-x0<T*Q('.0013'))
    _,x1,_,v1=map(Q,bounds[1])
    deficit=A-V(x1)-v1**2/2
    X=Q('.00118')
    require(deficit>Q('.0000162') and V(X)>A-deficit)
    require(6*A*X*(D-X)/D**3>1 and v1<T)
    return dict(min_surplus_0=float(gain),max_loss_0=float(cost),min_deficit_1=float(deficit))


def check(folder):
    for m in range(2):
        xa,xb,ua,ub=map(Q,bounds[m])
        for n in (8192,16384):
            d=json.loads((folder/f'timing-{m}-{n}.json').read_text())
            trial=next(x for x in d['bisection'] if abs(x['delay']-.0023125)<1e-15)
            p={k:Q(str(v)) for k,v in trial['cut_to_switch'].items() if k!='spectrum'}
            require(xa<=p['phi']<=xb and ua<=p['u']<=ub and Q('.00024')<=p['r']<=Q('.00026'))
            require(Q('4.69')<=p['a']<=Q('4.70') and Q('-.014')<=p['H']<=Q('-.013'))
            require(Q('9.42')<=p['mu']+p['junction']<=Q('9.46'))
            require(trial['crest']==(m==0) and trial['thermal']['screen']==(m==0))


if __name__=='__main__':
    check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'raw')
    print(json.dumps(prove()))
