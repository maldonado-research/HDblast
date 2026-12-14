"""Match the expanding shell to an explicitly four-dimensional GR control."""
from math import exp, log, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HC = 1.973269804e-16   # GeV m
MPL = 2.435e18        # GeV
MPC = 3.0856775814913673e22
RG = 299792458. / 70000.  # c/H0 in Mpc
T0 = 2.72548*8.617333262e-14   # GeV
DOF = 106.75
PIVOT = .05    # inverse Mpc
TARGET = 2.1e-9

def theta(w):
    """T L divided by sqrt(Mpl L), at thermal equilibrium."""
    return (180*w/(pi*pi*DOF))**.25

def hubble(z,u,w):
    return sqrt(z*z+u*u+2*w)

class History:
    """t=0 at the GR match. State is z, u, fluid and log(a)."""
    def __init__(self, row, strict=False):
        self.row = row
        m,g = self.m,self.g = row['m'],row['g']
        z = sqrt(2*.01272)-m*(row['p']-.0012*row.get('stretch',1.)-.000015)
        y = [z,row['u'],row['fluid'],log(row['a'])]
        self.jump = hubble(*y[:3])/row['H']-1

        def rhs(t,X):
            z,u,w,A = X
            H = hubble(z,u,w)
            return [-m*u,m*z-(3*H+g)*u,g*u*u-4*H*w,H]
        def decelerate(t,X):
            z,u,w,A = X
            return z*z-2*u*u-2*w
        decelerate.direction = -1
        decelerate.terminal = True

        def integrate(t,tmax,initial,events=None):
            f=solve_ivp(rhs,(t,tmax),initial,dense_output=True,events=events,
                        method='DOP853',max_step=1. if strict else 2.,
                        rtol=2e-12 if strict else 1e-10,atol=[2e-19,2e-19,1e-22,1e-13])
            assert f.success and np.min(f.y[2])>0
            assert max(f.y[0])<sqrt(2*.01272)-m*.000015
            return f
        self.early=integrate(0,10000,y,decelerate)
        assert self.early.status==1
        self.end=self.early.t[-1]
        self.log_end=self.early.y[-1,-1]
        dt=40*max(1/g,g/m**2)
        self.cut=self.end+dt
        self.late=integrate(self.end,self.cut,self.early.y[:,-1])
        z,u,w,A=self.late.y[:,-1]
        self.fluid=2*w/hubble(z,u,w)**2
        _,_,w1,A1=self.late.sol(self.cut-.1*dt)
        self.drift=abs(log(w/w1)+4*(A-A1))
        assert self.fluid>.999999 and self.drift<1e-6,(self.fluid,self.drift)
        # R0 = a_cut L (T_cut/T0) (g_s,cut/g_s,0)^(1/3).
        self.scale=exp(A)*HC*theta(w)/T0*(DOF/(43/11))**(1/3)/MPC
        self.temp=theta(w)*MPL

    def state(self,t):
        return (self.early if t<=self.end else self.late).sol(t)
    def logk(self,length,k=PIVOT):
        return log(k*self.scale)+.5*log(MPL*length/HC)
    def K(self,length):
        return (RG/self.scale)**2*HC/(MPL*length)
    def length(self,K):
        return (RG/self.scale)**2*HC/(MPL*K)
    def clock(self,logk,x):
        def diff(t):
            z,u,w,A=self.early.sol(t)
            return logk-A-log(hubble(z,u,w)*x)
        assert diff(0)>0>diff(self.end),(self.m,self.g,x,diff(0),diff(self.end))
        return brentq(diff,0.,self.end,xtol=1e-11)

    def summary(self):
        return {k:self.row[k] for k in ['case','m','g','n']} | dict(
            H_relative_jump=self.jump,N_match_to_end=self.log_end-log(self.row['a']),
            t_end=self.end,t_cut=self.cut,fluid_fraction=self.fluid,
            min_length_m=self.length(.01),K_10nm=self.K(1e-8),
            cut_T_10nm_GeV=self.temp/sqrt(MPL*1e-8/HC))
