"""Differentiate the first-ray map on two evolving backgrounds and a static control."""
from math import exp, cosh, tanh, log, sqrt, sinh, log1p
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

def propagate(geometry,start,end,launch,variations):
    def field(x,p):
        U,B,M,A,_=geometry(x)
        y,l,ang,T,W=p[:5]
        w=U+B*y
        h=exp(l)
        k=6*M*w*w-1
        Gminus=2*A*y+(1-M*(6*U*U+4*U*B*y+B*B*y*y))*y*y
        D=A+y*(1-M*(6*U*U+6*U*B*y+2*B*B*y*y))
        result=[(np.expm1(2*l)-Gminus)/2,-D,h,h*W,h*k*T]
        for j in range(5,len(p),5):
            dy,dl,_,dt,dw=p[j:j+5]
            result.extend([h*h*dl-D*dy,k*dy,h*dl,h*(dw+W*dl),
                           h*(k*dt+(k*dl+12*M*w*B*dy)*T)])
        return np.array(result)
    initial=np.array([0.,launch,0.,0.,1.])
    if variations:
        initial=np.r_[initial,-field(start,initial),[0.,1.,0.,0.,0.]]
    sol=solve_ivp(field,(start,end),initial,method='DOP853',max_step=(end-start)/12,
                  rtol=2e-12,atol=3e-16)
    assert sol.success
    p=sol.y[:,-1]
    return p,field(end,p)[:5]

def shoot(geo,e,angle,end=None):
    fixed=end is not None
    f=end if fixed else e+angle
    lam=.5*geo(e)[3]*(f-e)
    for _ in range(7):
        p,flow=propagate(geo,e,f,lam,True)
        launch=p[10:15]
        if abs(p[0])<3e-17 and (fixed or abs(p[2]-angle)<2e-15):
            break
        if fixed:
            lam-=p[0]/launch[0]
        else:
            jac=np.column_stack([launch,flow])[[0,2]]
            dl,df=np.linalg.solve(jac,[p[0],p[2]-angle])
            lam-=dl
            f-=df
    else:
        raise AssertionError('landing iteration')
    assert lam>0 and p[1]<0 and p[3]>0
    b=1/cosh(lam)
    end_b=1/cosh(p[1])
    de=p[5:10]-p[5]*launch/launch[0]
    df=flow-flow[0]*launch/launch[0]
    assert abs(de[2]+1/b)<2e-12 and abs(df[2]-1/end_b)<2e-12
    mu=tanh(lam)
    L=-mu*(-p[5]/launch[0])
    Lstar=L-mu*(-flow[0]/launch[0])*end_b/b
    q=-de[3]/p[3]
    return f,-.5*log1p(sinh(lam)**2),log(p[3]),np.array([L,Lstar,q])

def slope(geo,angle):
    f,lnb,_,v=shoot(geo,0.,angle)
    # Fixed landing clock and fixed landing angle are different shooting problems.
    # Differentiate with nearby emission events in each problem independently.
    def differences(d):
        p=shoot(geo,d,angle,f)
        m=shoot(geo,-d,angle,f)
        return np.array([p[1]-m[1],shoot(geo,d,angle)[1]-shoot(geo,-d,angle)[1],m[2]-p[2]])/(2*d)
    dx=angle*.002
    fd=(4*differences(dx/2)-differences(dx))/3
    assert abs(fd[0]-v[0])<2e-10 and abs(fd[1]-v[1])<2e-10 and abs(fd[2]-v[2])<2e-8
    U,_,_,_,H=geo(0.)
    L,Lstar,q=v
    K=((9*L+7*Lstar+q)*U-9*H)/7
    assert .89<7*angle*K/U<1.12
    return exp(lnb),K,angle-f

def run(line,background):
    a=4.6
    M=9.44
    B=sqrt(1+a**-2-M/a**4)
    A=a*(a**-2-2*M/a**4)/B
    static=lambda x: (1/a,B,M,A,0.)
    rows=[]
    for case,R in [('static',0.)]+[(v,r) for v in ['0-16384','1-16384'] for r in [-.3,.3]]:
        def make(count):
            if case=='static':
                return static
            nodes=np.linspace(-.001,.107,count)
            return CubicSpline(nodes,background(line,case,R,nodes,geometry=True),extrapolate=False)
        geo=make(1025)
        ans=np.array([slope(geo,k/47) for k in (1,5)])
        if case!='static':
            coarse=make(257)
            check=np.array([slope(coarse,k/47) for k in (1,5)])
            assert max(abs(ans[:,0]-check[:,0]))<1e-11 and max(abs(ans[:,1]-check[:,1]))<2e-8
        else:
            assert abs(ans[0,1]*7*a/47-1.000253588)<1e-8
            assert abs(ans[1,1]*35*a/47-1.006336646)<1e-8
        ratio=ans[1,0]/ans[0,0]
        near,far=ans[:,1]
        assert 1.14<near-far<1.21
        rows.append(dict(case=case,R=R,near_K=near,far_K=far,D0_ppm=1e6*(1-ratio),
                         D_slope_ppm=1e6*ratio*(near-far),near_gain_nrad=1e9*ans[0,2],far_gain_nrad=1e9*ans[1,2]))
    return rows
