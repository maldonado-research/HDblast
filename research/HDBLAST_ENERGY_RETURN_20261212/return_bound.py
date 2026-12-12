"""Conditional inequalities for the Cloud 8 cohort data. See return_bound.md."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
import numpy as np

ROOT=Path(__file__).resolve().parent
# Units for cohort counts, energy, velocity and the integration clock.
Q=10**20
V=10**12
T=10**6
GRID=2
H=F(1,GRID)
AL=F('.99997')
GU,GL=F('1.7828'),F('1.7469')
CLOW,CHIGH=F('1.410e-9'),F('1.411e-9')
MU=F('.28612')
PI=F('3.14159')
T2=F('.093')
S_MAX=105000
XMAX=F('2e-6')
P_MAX=900


def need(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def ceildiv(x,y):
    return -((-x)//y)


def floorq(x):
    return x.numerator//x.denominator


def ceilq(x):
    return -floorq(-x)


def sqrt_lo(x):
    return isqrt(x.numerator//x.denominator)


def sqrt_hi(x):
    return sqrt_lo(x)+1


def exp_upper(x):
    # Upper bound for exp(-x) by (1+x/2**36)**(-2**36).
    a=10**40
    y=ceilq(a/(1+x/(2**36)))
    for _ in range(36):
        y=ceildiv(y*y,a)
    return F(y,a)


def exp_lower(x):
    a=10**40
    y=max(0,floorq(a*(1-x/(2**36))))
    for _ in range(36):
        y=(y*y)//a
    return F(y,a)


def shell(z,pulse,inputs):
    # Geometry bootstrap. Time from the electric zero, using the prescribed signal.
    lam,B,mass,a0=map(lambda key:F(z[key]),('rate','B','mu','a0'))
    proper=57000*F('6.582119569e-25')*F('50e-6')/(F('1.973269804e-16')*lam)
    need(proper<F('2.11e-17'),'proper half-return time')
    t0=F(z['t'])
    span=F(S_MAX,1)/lam
    inc=inputs['inputs'][f'{pulse}-16384']['incident']
    need(F('452540941')<lam<F('452540942') and z['x2']==z['y2']==0,'clock and projection')
    need(F(inc[0][0])<t0<t0+span<F(inc[-1][0]),'incident coverage')
    for a,b in zip(inc,inc[1:]):
        need(a[0]<b[0],'incident order')
        if F(b[0])>=t0 and F(a[0])<=t0+span:
            need(0 < a[1] < F('.65') and 0 < b[1] < F('.65'),'incident range')
    a,H0,phi,u=map(lambda key:F(z[key]),('a','H','phi','u'))
    need(F('-.014')<H0<F('-.013') and F('.152')<u<F('.15511'),'initial slopes')
    need(F('.000193')<phi<phi+F('.156')*span<F('.000230'),'scalar range')
    need(F('.99997')<(a/a0)*(1-F('.02')*span)<a/a0<1,'relative radius')
    need(F('4.69')<a0*AL<a0<F('4.71'),'radius')
    need(F('.28611')<mass<MU and MU**2+F('.032')/PI<T2,'mass and transverse energy')
    need(F('.05')**2+XMAX**2 < F('.003'),'field bootstrap')
    # |r| and its trace are bounded by 1e-24 when D<1 and |y|<.05.
    need(F('2e-25')*(1+F('.003'))/AL**4 < F('1e-24'),'shell matter')
    need((F('6.4e9')*F('2e-25')*XMAX*F('.05')/AL**4 < F('1e-20')
          and 0<B<F('6.4e9')),'scalar wave source')
    need(F('.01272')+F('.156')**2/2+F('1e-24') < F('.03'),'total energy')
    # The potential slope lies between 8.5 and 9.86. The receiver port lies in (0,3.76).
    r=F(193,1200)
    q=F(230,1200)
    need(F('8.5')<F('63.6')*r*(1-r)<F('63.6')*q*(1-q)<F('9.86'),'V slope')
    need((95/F('3.76')/(1+F(193,69)**2))**10 < 193**2+F('.01'),'port')
    need(F('3.76')*F('.156')<F('.65'),'reflected amplitude')
    need(F('.65')**2/F('.152')+3*F('.02')*F('.156')+F('1e-20') < F('8.5'),
         'u decreasing')
    need(u-span*(F('9.86')+F('3.76')**2*F('.156')+F('1e-20')) > F('.152'),
         'u floor')
    need(F('8.5')-F('.65')**2/F('.152')-3*F('.02')*F('.156')-F('1e-20') > 5,
         'strict upper derivative')
    need(F('9.86')+F('3.76')**2*F('.156')+F('1e-20') < F('12.1'),
         'lower derivative')
    # A mass in [9,10] stays in [8,11], and -0.02<H<0 holds.
    mass_slope=2*F('4.71')**4*(1+F('.03')+F('.02'))*2*F('.65')**2
    h_slope=(1/F('4.69')**2+2*11/F('4.69')**4+
             F('1.03')*(3*F('.156')**2+F('5e-24'))+2*F('.65')**2)
    need(span*mass_slope<1 and span*h_slope<F('.006'),'background closure')
    need(GL<AL*(B*F('.152')-3/F('4.69'))/lam and B*F('.15511')/lam<GU,
         'drive range')
    need(CLOW<3/(a0*lam)<CHIGH,'magnetic conversion')
    x=F(z['x'])
    need(0 < x-CHIGH*P_MAX < x < XMAX,'magnetic range')


def prepare(z,pulse):
    """Enclose cohort weights and initial energy using exact dyadic inputs."""
    data=np.load(ROOT/f'birth{pulse}.npy',allow_pickle=False)
    A=F(z['potential'])
    need(data.ndim==2 and data.shape[1]==3 and data.dtype==np.float64,'birth data')
    lo=[0]*(1500*GRID)
    hi=lo.copy()
    emin=emax=0
    for birth,y,count in data:
        b=A-F(float(birth))
        n=F(float(count))
        need(0 < b < 1500 and 0 < y < F('.032') and n>0,'old population')
        idx=floorq(b*GRID)
        lo[idx]+=floorq(n*Q)
        hi[idx]+=ceilq(n*Q)
        emin+=floorq(n*b*Q*GRID)
        emax+=ceilq(n*(b+T2/(2*b))*Q*GRID)
    need(sum(hi)<4*10**14 and F(emax,Q*GRID)+XMAX**2/2<F('.003'),'old weight and energy')
    need(1-2*exp_upper(PI*F('.28611')**2*AL**2/F('.032'))>F('.999'),'dephased floor')
    # Allow up to 1e-24 of total shell matter in an initial projection by the junction.
    phi=F(z['phi'])
    f=phi/F('.0012')
    a,H0=F(z['a']),F(z['H'])
    e=F('.01272')*f**2*(3-2*f)+F(z['u'])**2/2
    for excess in (F(0),F('1e-24')):
        m=a**4*(H0**2+a**-2-(e+excess)*(2+e+excess))
        need(9<m<10,'initial junction mass')
    return lo,hi,emin,emax


def old_curve(lo,hi):
    """Conduction-current brackets and off-axis energy by momentum cell."""
    # For a separated cell with gap d, the velocity deficit is <= min(1,T2/(2*d*d)).
    r=[F(max(0,j-1),GRID) for j in range(len(lo))]
    vel=[0 if not b else max(0,floorq(V*(1-T2/(2*b*b)))) for b in r]
    tau=[ceilq(V*min(F('.31'),T2/b)) if b else ceilq(V*F('.31')) for b in r]
    need(T2<F('.31')**2,'transverse square root')
    mass=sum(hi)
    prefix=0
    for i in range(P_MAX*GRID):
        # Odd in b-p. A cloud in bin i may have either sign.
        left=sum(w*v for w,v in zip(lo[i+1:],vel[1:]))
        right=sum(w*v for w,v in zip(lo[:i][::-1],vel[1:]))
        old_lo=left//V-prefix-hi[i]
        old_hi=mass-prefix-right//V
        off=sum(w*t for w,t in zip(hi[:i][::-1],tau[1:]))
        off+=sum(w*t for w,t in zip(hi[i:],tau))
        prefix+=hi[i]
        yield old_lo,old_hi,ceildiv(off,V)


def new_source(w):
    """Bound the number of new charge carriers per unit of reversed potential."""
    if w==0:
        return 0,F(0)
    y=F(w,V)
    k=PI*F('.28611')**2*AL**2
    upper=F('.303')**2/(2*PI**3)*y*exp_upper(k/y)
    return ceilq(upper*Q),MU**2+y/PI


def min_source(w):
    if w==0:
        return 0
    y=F(w,V)
    pi_hi=F(22,7)
    k=pi_hi*MU**2
    return floorq(F('.999')*Q*F('.303')**2/(2*pi_hi**3)*y*exp_lower(k/y))


def certify(pulse,inputs):
    z=json.loads((ROOT/f'zero{pulse}.json').read_text())
    shell(z,pulse,inputs)
    lo,hi,emin,emax=prepare(z,pulse)
    old=list(old_curve(lo,hi))
    rough=enclose(z,old,emin)
    common=enclose(z,old,emin,rough=rough)
    check_result(pulse,False,z,emin,emax,common)
    active=enclose(z,old,emin,rough=common,full=True)
    tight=enclose(z,old,emin,rough=active,full=True)
    check_result(pulse,True,z,emin,emax,tight)


def enclose(z,old,emin,rough=None,full=False):
    x=F(z['x'])
    lam=F(z['rate'])
    u=F(z['u'])
    B=F(z['B'])
    # All energy variables are integers in units 1/(Q*GRID).
    # Current units are 1/Q, source units are 1/Q per potential.
    Kmin=Kmax=work_min=work_max=0
    need(F('.317')**2>F('.1') and F('.28611')*AL>F('.286'),'transverse margins')
    need(F('6e-6')*MU*(1-AL)<F('2e-10'),'mass work bound')
    lows=[]
    nsum=0
    cells=[]
    tau=[]
    tlo=thi=0
    while_positive=True
    wmin=wmax=0
    for j,(old_l,old_h,old_tau) in enumerate(old):
        p=F(j,GRID)
        xl=x-CHIGH*(p+H)
        xh=x-CLOW*p
        gl,gu=GL,GU
        if rough is not None and j<len(rough):
            dtlo=F(rough[j-1]['tlo'],T)/lam if j>0 else F(0)
            dthi=F(rough[j]['thi'],T)/lam if rough[j]['thi'] else F(S_MAX)/lam
            gl=max(gl,AL*(B*(u-F('12.1')*dthi)-3/F('4.69'))/lam)
            gu=min(gu,B*(u-5*dtlo)/lam)
            need(gl<=gu,'local drive')
        incoming=min_source(min(rough[j-1]['wmin'],rough[j]['wmin'])) if (
            full and rough is not None and 0<j<len(rough) and rough[j]['thi']) else 0
        lower_new=(sum(s*t for s,t in zip(reversed(lows),speed_floor))//(GRID*V)
                   +floorq(F('.286')*incoming)) if full else 0
        lows.append(incoming)
        upper=old_h-floorq(Q*gl*xl)-lower_new
        prevmin,prevmax=wmin,wmax
        Kmax+=upper
        wmax=sqrt_hi(F(2*max(0,Kmax)*V**2,Q*GRID))
        top=max(prevmax,wmax)
        need(F(top,V)<F('.05'),'electric bootstrap')
        source,r2=new_source(top)
        nsum+=source
        tau.append(source)
        need(r2<F('.1'),'new transverse bound')
        new_weight=ceildiv(nsum,GRID)
        need(new_weight<2*10**14,'new cohort count')
        Jnew=new_weight+ceilq(F(source)*F('.317'))
        lower=old_l-Jnew-ceilq(Q*gu*xh)
        Kmin+=lower
        wmin=sqrt_lo(F(2*max(0,Kmin)*V**2,Q*GRID))
        work_min+=old_l-Jnew
        work_max+=old_h-lower_new
        need(wmax+prevmax>0,'time integral')
        tlo+=floorq(2*AL*T*V/(GRID*(wmax+prevmax)))
        if Kmin<=0:
            while_positive=False
        if while_positive:
            thi+=ceildiv(2*T*V,GRID*(prevmin+wmin))
        nt=ceildiv(sum(s*t for s,t in zip(reversed(tau),tau_bound)),GRID*V)
        # D = D0 - work plus the signed mass work. Include the full cell.
        dmin=emin-max(work_max,work_max-old_h+lower_new)-ceilq(F('2e-10')*Q*GRID)
        need(dmin>0,'positive energy')
        stress_loss=F(3*(old_tau+nt)*GRID,2*dmin)
        cells.append(dict(p=p+H,old_l=old_l,old_h=old_h,upper=upper,lower=lower,
                          wmin=wmin,wmax=wmax,tlo=tlo,thi=thi if while_positive else None,
                          min_work=work_min, max_work=work_max,
                          pressure_loss=stress_loss, newN=new_weight, Jmin=old_l-Jnew, Jmax=old_h-lower_new))
        if Kmax<0:
            # This cell cannot be completed. Its interior is still enclosed.
            return cells
    raise ArithmeticError('no negative ceiling before the potential limit')


tau_bound=[ceilq(V*min(F('.317'),F('.1')*GRID/(i-1))) if i>1 else ceilq(F('.317')*V)
           for i in range(P_MAX*GRID)]


speed_floor=[0]+[floorq(V*(1-F('.1')/(2*(i*H)**2))) for i in range(1,P_MAX*GRID)]


# Endpoints rounded outward in return_bound.md. Rows use (pulse, stronger source floor).
# p at witness, time bracket at witness, peak return fraction bracket, next-zero
# time bracket, next-zero momentum bracket, net fraction at next zero, field bracket.
CLAIMS={
    (0,False):(632,63100,64320,'.837','.885',68000,76700,730,794,'.755','.813','.02829','.03010'),
    (1,False):(642,67450,69060,'.839','.886',72600,81700,740,804,'.760','.817','.02824','.03010'),
    (0,True):(641,63600,64570,'.843','.851',70100,72900,744,756,'.764','.788','.0284','.02891'),
    (1,True):(651,67980,69270,'.845','.853',74400,77900,753,766,'.768','.793','.02835','.02891'),
}


def check_result(pulse,full,z,emin,emax,cells):
    p,t1,t2,fmin,fmax,t3,t4,p1,p2,endlo,endhi,e1,e2=CLAIMS[pulse,full]
    # Positive at the start and throughout each completed cell up to the momentum p1.
    need(cells[0]['lower']>Q*F('1e-7'),'initial reversal')
    need(cells[p1*GRID-1]['thi'] is not None and cells[p1*GRID-1]['thi']<T*S_MAX
         and cells[-1]['p']<=p2,'potential interval')
    need(all(row['Jmin']>0 for row in cells[:p*GRID]),'positive current to witness')
    need(all(row['Jmax']<0 for row in cells[690*GRID:]),'negative current past 690')
    witness=cells[p*GRID-1]
    need(witness['tlo']>t1*T and witness['thi']<t2*T,'witness time')
    need(witness['min_work']>F(fmin)*emax and max(c['max_work'] for c in cells)<F(fmax)*emin,
         'net work bracket')
    half=cells[(336 if not pulse else 341)*GRID-1]
    need(2*half['min_work']>emax and half['thi']<(52600 if not pulse else 57000)*T,'half return')
    need(max(row['pressure_loss'] for row in cells)<F('.00011' if full else '.00016'),
         'pressure difference')
    need(max(row['wmin'] for row in cells[:p1*GRID])>F(e1)*V and
         max(row['wmax'] for row in cells)<F(e2)*V*AL**2,'physical peak')
    # The absolute electric field is at most .03010. Its energy never reaches 19%.
    need(F(e2)**2*Q*GRID<2*F('.19')*emin,'electric energy ceiling')
    # Once p reaches 720 the acceleration is strictly negative up to the first recross.
    j=720*GRID
    r=cells[j-1]
    a=-max(row['upper'] for row in cells[j:])
    b=-min(row['lower'] for row in cells[j:])
    need(0<a<=b and r['thi'] is not None,'closing derivative')
    lower=F(r['tlo'],T)+AL*F(r['wmin']*Q,b*V)
    upper=F(r['thi'],T)+F(r['wmax']*Q,a*V)
    need(t3<lower<upper<t4<S_MAX,'next electric zero')
    # The return at the next zero is the integral of g x dp.
    x=F(z['x'])
    p_lo=cells[next(j for j,r in enumerate(cells) if r['thi'] is None)-1]['p']
    p_hi=cells[-1]['p']
    need(GL*(x*p_lo-CHIGH*p_lo**2/2)*Q*GRID > F(endlo)*emax and
         GU*(x*p_hi-CLOW*p_hi**2/2)*Q*GRID < F(endhi)*emin,'return at next zero')
    need(XMAX**2*Q*GRID < 2*F('1e-9')*emin,'magnetic correction')
    print(f"Pulse {pulse}, multiplier floor {'.999' if full else '0'}: "
          f"maximum net return between {fmin} and {fmax}, next zero in ({t3}, {t4}).")


if __name__=='__main__':
    data=json.loads((ROOT/'base'/'input.json').read_text())
    for i in (0,1):
        certify(i,data)
    print("All rational bounds verified.")
