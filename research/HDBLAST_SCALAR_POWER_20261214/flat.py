"""Flat GR control. Inputs dimensionless in study conventions."""
import numpy as np
from math import sqrt,pi,exp,gamma
from scipy.special import jv
from scipy.integrate import quad, solve_ivp

def background(z,u,w,m=.03,g=.01):
    H=sqrt(u*u+z*z+2*w)
    return H,np.array([-m*u,-(3*H+g)*u+m*z,g*u*u-4*H*w])
def response(z,u,w,k,m=.03,g=.01):
    H,(dz,du,dw)=background(z,u,w,m,g)
    h=u*u+4*w/3
    F,P,D,Q=np.eye(4)
    E=u*P-m*z*F+D
    q=Q-u*F
    p=u*P+m*z*F+D/3
    A=-3*q/H
    S=3*E/H
    T=np.stack([P+u*A,du*A-(3*H+g)*P-(k*k+m*m)*F-u*S,
                dw*A-4*H*D-(4*w/3)*S+k*k*Q+2*g*u*P,
                -3*H*Q-D/3-(4*w/3)*A-g*u*F])
    b=np.array([0.,1.,-u,0.])
    C=E-3*H*q
    qdot=q@T-du*F
    Edot=E@T+du*P-m*dz*F
    assert np.max(abs(qdot+3*H*q+p+h*A))<1e-13
    assert np.max(abs(Edot-3*H*qdot+9*h*q+(3*H+3*h/H)*C-k*k*q))<1e-13
    assert abs(E@b)+abs(q@b)<1e-13
    return T,b,-H*q/h,-E/(3*h)
def adiabatic(z,u,w,m=.03,g=.01):
    H,(dz,du,dw)=background(z,u,w,m,g)
    return np.array([u,du,dw,-4*w/3])/H
def check(z,u,w,m=.03,g=.01):
    H,rhs=background(z,u,w,m,g)
    T,b,R,Z=response(z,u,w,0,m,g)
    y=adiabatic(z,u,w,m,g)
    step=1e-5
    state=np.array([z,u,w])
    dy=(adiabatic(*(state+rhs*step),m,g)-adiabatic(*(state-rhs*step),m,g))/(2*step)
    return np.max(abs(dy-T@y)), R@y, Z@y
def desitter(H,g,start,stop=1e-6):
    nu=(3+g/H)/2
    def rhs(n,c):
        x=exp(-n)
        mat=np.array([[0,1],[-x*x,-2*nu]])
        C=c.reshape(2,2)
        return (mat@C+C@mat.T+np.diag([0,x**3])).ravel()
    v=solve_ivp(rhs,(-np.log(start),-np.log(stop)),[0]*4,method="DOP853",rtol=1e-10,atol=1e-13)
    I=gamma(nu)**2*gamma(2*nu-2)*gamma(1.5)/(gamma(nu-.5)**2*gamma(2*nu-.5))
    ix=quad(lambda x:x*x*(2**(nu-1)*gamma(nu)*jv(nu,x)*x**(-nu))**2,0,start,epsabs=1e-13,epsrel=1e-13)[0]
    return I,ix,v.y[0,-1]
if __name__=='__main__':
    for a in [(.134,.0097,.000002),(.04,.02,.0001),(.000001,.000001,.001)]:
        print(check(*a))
        response(*a,30)
    for x in [1,3,5,10,30,100]:
        print(x,desitter(.1335649977715463,.01,x))
