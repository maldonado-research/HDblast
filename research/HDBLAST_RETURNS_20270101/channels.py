"""Integer comparisons for the two reciprocal filters. All tick roundings go outwards."""
from math import isqrt
from fractions import Fraction as Q
from bisect import bisect_right

# Frequencies measured in millionths, s = R/R_a in thousandths.
F = 10**6
T = 10**16
S = 1000
SHORT, LONG = Q('.00075'), Q('.00225')
TAU = Q('.00343')
GAMMA = Q('.05')
MASS2 = Q(260,3)


def up(p,d):
    return (p+d-1)//d


def grid(first,last,step):
    vals=[first*F]
    while vals[-1]<last*F:
        vals.append(min(last*F,up(vals[-1]*(step+1),step)))
    return vals


def square(lo,hi):
    return (0 if lo<=0<=hi else min(lo*lo,hi*hi),max(lo*lo,hi*hi))


def pieces(l,h,lag):
    # A^-1 = 1/2 + D/omega + E*omega. Store D,E in ticks.
    l,h=Q(l,F),Q(h,F)
    a,b=MASS2-h*h,MASS2-l*l
    f,g=10+TAU*a,10+TAU*b
    def poly(c,d,k,m):
        u,v=square(c,d)
        y,z=square(k,m)
        return int(T*(u+l*l*y)/(2*h)), -int(-T*(v+h*h*z)//(2*l))
    return (*poly(a,b,f,g), *poly(GAMMA+lag*a,GAMMA+lag*b,
                                  TAU*GAMMA+lag*f,TAU*GAMMA+lag*g))


def filters(l,h):
    base=pieces(l,h,0)
    short=pieces(l,h,SHORT)
    long=pieces(l,h,LONG)
    matched=pieces(l,h,TAU)
    # The two squared-vector components give D*E >= 1/16,
    # with D=P/(2q) and E=Q/(2q).
    all_lags=(base[0],base[1],T*T//(16*base[1]),None)
    return (l,h,base,short,all_lags,long,matched)


def occupations(w,s,temp):
    # x=w*s/temp. Bernoulli gives exp(x)>= (1+x/N)^N and
    # exp(-x)>= (1-x/N)^N. Repeated downward squaring at 10^-40.
    N=1<<32
    one=10**40
    den=temp*F*S*N
    p=one+one*w*s//den
    m=one-up(one*w*s,den)
    assert 0<m<one<p
    for _ in range(32):
        p=p*p//one
        m=m*m//one
    return T*m//(one-m),up(T*one,p-one)


def integral(step,ds):
    ws=grid(1,16000,step)
    qs=[0]+[v//100 for v in grid(1,1600000,step)]
    assert qs[-1]==ws[-1] and min(qs[1:])>0
    cells=[filters(l,h) for l,h in zip(qs[1:],qs[2:])]
    # Entries after dividing by T^2 give integrals of q dq times angular and transmission factors.
    lower=upper=delayed=low_short=high_long=0
    for wl,wh in zip(ws,ws[1:]):
        first=up(T*T*qs[1]**2,2*F**2)
        every=slower=slow=first
        tail=[0]
        early=[0]
        for l,h,d,short,all_lags,long,e in cells:
            if l>=wh:
                break
            angle_hi=up(isqrt((wh*wh-l*l)*T*T)+1,wh)
            volume=h*h-l*l
            def upper_cell(piece):
                dl,_,el,_=piece
                inverse=T//2+dl*F//wh+el*wl//F
                trans=min(T,up(T*T,inverse))
                return up(volume*angle_hi*trans,2*F*F)
            every+=upper_cell(all_lags)
            slower+=upper_cell(long)
            slow+=upper_cell(e)
            if h<=wl:
                angle_lo=isqrt((wl*wl-h*h)*T*T)//wl
                _,dh,_,eh=d
                inverse=T//2+up(dh*F,wl)+up(eh*wh,F)
                tail.append(volume*angle_lo*(T*T//inverse)//(2*F*F))
                inverse=T//2+up(dh*F,wl)+up(max(eh,short[3])*wh,F)
                early.append(volume*angle_lo*(T*T//inverse)//(2*F*F))
        for col in [tail,early]:
            for j in range(len(col)-2,0,-1):
                col[j]+=col[j+1]
            col.append(0)
        v=wh**3-wl**3
        for s in range(S,3592,ds):
            top=min(3592,s+ds)
            scale=top**6-s**6
            upper_weight=v*scale*occupations(wl,s,400)[1]
            upper+=upper_weight*every
            high_long+=upper_weight*slower
            delayed+=upper_weight*slow
            if top<=3580:
                # Whole cell outside the maximum cone, exclude q=0 strip.
                num=wh*(129000*S*S-34045*s*S)
                i=bisect_right(qs,num//(10**6*s*s))
                weight=v*scale*occupations(wh,top,395)[0]
                lower+=weight*tail[min(i,len(tail)-1)]
                low_short+=weight*early[min(i,len(early)-1)]

    # Exact weights: integral omega²domega=delta omega³/3 and s^5ds=delta s^6/6.
    factor=Q(1,18*F**3*S**6*T**3)
    # 4 beta T_a /(8 zeta(5) y T_a^5). Bound zeta independently.
    low=factor*Q('.1901646')/(2*Q('1.0370')*Q('.129')*400**5)
    high=factor*Q('.1901648')/(2*Q('1.0369')*Q('.123')*399**5)
    tail = Q('1e-7')
    return high*upper+tail, low*lower, high*delayed+tail, low*low_short, high*high_long+tail


def check():
    # Nondecreasing inverse transmission for h>=LONG.
    c=10+TAU*MASS2
    a=1-2*TAU*c
    b=c*c-2*MASS2-75**2*TAU**2
    d=MASS2**2-75**2
    assert a>0 and 4*a*d>b*b and LONG>GAMMA/75
    # Check dropped Planck tails with an elementary exponential bound.
    z5=sum(Q(1,j**5) for j in range(1,21))
    assert Q('1.0369')<z5<z5+Q(1,4*20**4)<Q('1.0370')
    assert 395*S>100*3592
    from math import factorial
    exp40=sum(Q(40**j,factorial(j)) for j in range(81))
    tail=Q(1,96*100**4)+(40**4+4*40**3+12*40**2+24*40+24)/(24*(exp40-1))
    assert 4*Q('.1901648')*Q('2.592')*Q('1.001')**2/Q('.123')<17
    assert 17*tail<Q('1e-7')
    # Interval comparisons. W initially 1, no independent incoming beam.
    assert 399**4*Q('.98')>395**4 and Q('399.5')**4*Q('1.001')<400**4
    assert Q('1.0072')**2*(1-Q('.11810')**2)>1
    assert Q('.019')*Q('.0072')<Q('.001')
    assert Q('.019')<Q('.02')
    rho=Q('.00826831')*Q('1.001')
    loss=rho*rho/(2*Q('.123'))+rho*Q('1.2381')*Q('.019')+Q('1e-48')
    assert Q('.12886025')-loss>Q('.12816')+Q('.000004')
    assert Q('3.580')**2*Q('.01')==Q('.128164')
    assert 1-Q('.0110')+Q('.019')*Q('.0072')<Q('.9892')
    assert 1-Q('.0123')+Q('.019')*Q('.0072')<Q('.9879')
    vals=integral(90,8)
    for name,value in zip(('all upper','direct escape lower','matched upper',
                           'short escape lower','long upper'),vals,strict=True):
        print(name, float(value))
    all_high,direct,matched,short,long=vals
    assert all_high<Q('.019') and direct>Q('.0123') and matched<Q('.0062')
    assert short>Q('.0110') and long<Q('.0092')
    # Stress test allowing 5% pointwise deviations in the emission law.
    boost, drop = Q('1.05'), Q('.95')
    generous = boost*Q('.019')
    assert generous<Q('.02') and generous*Q('.0072')<Q('.001')
    loss=rho*rho/(2*Q('.123'))+rho*Q('1.2381')*generous+Q('1e-48')
    assert Q('.12886025')-loss>Q('.128164')
    assert 1-drop*Q('.0110')+generous*Q('.0072') < Q('.9897')
    assert 1-boost*Q('.0092') > Q('.9903')
    print('Both lag ranges verified, also with 5% local emission uncertainty.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
