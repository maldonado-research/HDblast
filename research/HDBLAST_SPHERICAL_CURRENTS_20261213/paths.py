"""Check conditional bounds and individual pair trajectories on the unit three-sphere."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parent
MU = 0.28611890789888017
RATE = 452540941.06380904
A0 = 4.69999989339909
H = 1/(A0*RATE)
KINDS = ('pole', 'cold', 'transverse')
# Entries are signed multipliers of the angular and magnetic terms.
MULTIPLIERS = np.array([0., 1., -1., .5, -.5])


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def bounds():
    delta = F(745008-400000, 452540941)/F('4.69')
    require(delta < F('.00016256'), delta)
    for j,limit in [(1,'1.46e-7'),(10,'2.65e-7')]:
        require((10+j)*delta**2/2 < F(limit), j)
    print('Maximum angular path', float(delta), 'relative pole loss limits',
          float(11*delta**2/2), float(20*delta**2/2))


def sample(pulse, same):
    with np.load(ROOT/'paths.npz') as data:
        v=dict(zip(data['labels'],data[('mainsame' if same else 'mainapart')+str(pulse)].T))
    return v['s'],np.column_stack([v[k] for k in ('alpha','x3','x12','y3','y12')])


def profiles(q, same):
    # Frame components are (Re P, -Im P, 0).
    r, i, u, w = q.T[:4]
    b = np.sqrt(11)*((r+1j*i) if same else (u+1j*w))**10
    return np.sqrt(2)*r, -np.sqrt(2)*i, b.real, -b.imag


def launch(same, y3, y12):
    state = np.zeros((len(KINDS),10))
    state[0,0 if same else 2]=1
    # Relative angle pi/2 in both geometries, |z_k|²=.9 for the short wave.
    phi1,phi2,t = (np.pi/18,0.,.9) if same else (0.,np.pi/20,.1)
    a,b = np.sqrt(t)*np.exp(1j*phi1),np.sqrt(1-t)*np.exp(1j*phi2)
    state[1:,:4]=[a.real,a.imag,b.real,b.imag]
    r,i,u,w = profiles(state,same)
    lhs,rhs = y3*r[-1]+y12*u[-1],y3*i[-1]+y12*w[-1]
    mag = np.hypot(lhs,rhs)
    state[-1,4:7]=np.array([-rhs/mag,lhs/mag,1])*np.sqrt(mag/(2*np.pi))
    return np.repeat(state,len(MULTIPLIERS),axis=0)


def follow(pulse,same,step):
    s,knots=sample(pulse,same)
    start,stop=432000.,745008.
    require(s[0]<=start and s[-1]>=stop, 'time domain')
    fit=CubicSpline(s,knots)
    da=fit.derivative()
    alpha,_,_,y3,y12=fit(start)
    state = launch(same,y3,y12)
    sig=np.tile(MULTIPLIERS,len(KINDS))

    def rhs(time,flat):
        q=flat.reshape(state.shape)
        z=np.empty_like(q)
        alpha,x3,x12,y3,y12=fit(time)
        r,i,u,w,p1,p2,p3=q.T[:7]
        omega=np.sqrt((MU*alpha)**2+p1*p1+p2*p2+p3*p3)
        a,b,c=p1/omega,p2/omega,p3/omega
        f,g,m,n=profiles(q,same)
        x,y=x3*f+x12*m,x3*g+x12*n
        # e1=(-conj(z2),conj(z1)), e2=i e1, e3=i z.
        z[:,0]=sig*H*(-a*u-b*w-c*i)
        z[:,1]=sig*H*( a*w-b*u+c*r)
        z[:,2]=sig*H*( a*r+b*i-c*w)
        z[:,3]=sig*H*(-a*i+b*r+c*u)
        z[:,4]=y3*f+y12*m+sig*c*y
        z[:,5]=y3*g+y12*n-sig*c*x
        z[:,6]=-sig*(a*y-b*x)
        z[:,7]=y3*(a*f+b*g)
        z[:,8]=y12*(a*m+b*n)
        z[:,9]=MU**2*alpha**2*da(time)[0]/omega
        return (z/alpha).ravel()

    # Relative tolerance dominates away from zero. Cap the step to vary temporal resolution.
    sol=solve_ivp(rhs,(start,stop),state.ravel(),method='DOP853',
                  rtol=2e-11,atol=2e-14,max_step=step)
    require(sol.success,sol.message)
    arr=sol.y.T.reshape(-1,*state.shape)
    rad=np.sum(arr[:,:,:4]**2,axis=-1)
    require(abs(rad-1).max()<2e-11,'unit radius')
    omega=np.sqrt((MU*fit(sol.t)[:,:1])**2+np.sum(arr[:,:,4:7]**2,axis=-1))
    defect=(omega-omega[:1]-np.sum(arr[:,:,7:],axis=-1))/(1+omega)
    require(abs(defect).max()<1e-10,'particle work')
    # Bound each trajectory's chord displacement.
    path=np.linalg.norm(arr[:,:,:4]-state[None,:,:4],axis=-1)
    require(path.max()<.00016256,'chord')
    final=arr[-1,:,7:9].reshape(len(KINDS),len(MULTIPLIERS),2)
    baseline=final[:,0]
    jump=(final[:,1]-final[:,2])*.5
    mean=.5*(final[:,1]+final[:,2])-baseline
    half=.5*(final[:,3]+final[:,4])-baseline
    return baseline,jump,mean,half


def main():
    bounds()
    expected = {
        (0,True): (1.24673, .013996, 2.541e-7),
        (1,True): (.806824, -.014151, -1.749e-7),
        (0,False): (96.3964, .378528, -1.639e-5),
        (1,False): (66.7971, .302418, -9.479e-6)}
    print('pulse geometry launch baseline3 half-split3 change3 change12')
    for pulse in (0,1):
        for same in (True,False):
            _,_,coarse,_=follow(pulse,same,500.)
            base,split,d,half=follow(pulse,same,250.)
            require(abs(d-coarse).max()<1e-8,'time comparison')
            require(abs(d-4*half).max()<1e-8,'quadratic check')
            require(abs(d[:,0]).max()<1.7e-5,'change in long work')
            require(abs(d[:,1]).max()<2.1e-4,'change in short work')
            require(np.allclose([base[1,0],split[1,0],d[1,0]],expected[pulse,same],
                                rtol=5e-4,atol=1e-11),'spot comparison')
            for n,kind in enumerate(KINDS):
                print(pulse, 'same' if same else 'apart',kind,
                      ' '.join(f'{v:.9g}' for v in [base[n,0],split[n,0],d[n,0],d[n,1]]))


if __name__=='__main__':
    main()
