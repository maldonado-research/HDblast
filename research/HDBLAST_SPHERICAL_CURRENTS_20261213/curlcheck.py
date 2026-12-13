"""Check the seven spatial profiles in release.py against intrinsic formulas."""
from pathlib import Path
import importlib.util
import numpy as np
from scipy.special import eval_jacobi, roots_legendre


def need(ok,message):
    if not ok:
        raise ArithmeticError(message)


def frame(z):
    # Dual frame in the order eta, Re theta, Im theta.
    a=np.array([-z[1].conjugate(),z[0].conjugate()])
    return np.array([1j*z,a,1j*a])


def profiles(z,same):
    """Polynomial construction independent of the angular component formulas."""
    i=0 if same else 1
    j=1-i
    t=abs(z[i])**2
    X=frame(z)
    def real(v):
        return np.array([0.,v.real,-v.imag])
    V=real(np.sqrt(11)*z[i]**10)
    modes=[real(np.sqrt(2)*z[0]),V]
    dt=2*np.real(z[i].conjugate()*X[:,i])
    # a = V dot grad(t). Differentiate the homogeneous polynomial explicitly.
    coef=(-2 if same else 2)*np.sqrt(11)
    a=coef*np.real(z[i]**11*z[j])
    da=coef*np.real(11*z[i]**10*z[j]*X[:,i]+z[i]**11*X[:,j])
    need(abs(dt@V-a)<2e-13,'radial derivative')
    for k in (1,2):
        l=10+2*k
        norm=np.sqrt((l+1)/11)
        L=norm*eval_jacobi(k,0,10,2*t-1)
        L1=norm*(k+11)*eval_jacobi(k-1,1,11,2*t-1)
        L2=0. if k==1 else norm*(k+11)*(k+12)
        U=L*V
        C=12*U+L1*np.cross(dt,V)
        G=-(L1*da+L2*a*dt)/(l*(l+2))
        P=(C+l*(U-G))/(2*(l+1))
        modes.append(P/np.sqrt((k+11)*(k+12)/((l+1)*(l+2))))
        if k==2:
            N=((l+2)*(U-G)-C)/(2*(l+1))
            modes.append(N/np.sqrt(k*(k-1)/(l*(l+1))))
        modes.append(G/np.sqrt(2*k*(k+11)/(l*(l+2))))
    return np.array(modes)


def geometry(same,z):
    """Fourth order centered directional derivatives along unit great circles."""
    h=1e-4
    fields=profiles(z,same)
    deriv=[]
    for X in frame(z):
        def value(a):
            return profiles(np.cos(a)*z+np.sin(a)*X,same)
        deriv.append((8*(value(h)-value(-h))-(value(2*h)-value(-2*h)))/(12*h))
    x,y,w=deriv
    curl=2*fields+np.array([y[:,2]-w[:,1], w[:,0]-x[:,2], x[:,1]-y[:,0]]).T
    div=x[:,0]+y[:,1]+w[:,2]
    modes=np.array([3,12,14,0,16,-14,0])
    return (np.max(abs(curl-modes[:,None]*fields)),np.max(abs(div[modes!=0])))


def compare_grid(release,same,count):
    n,l,m=12,5,4
    data=release.points(same,n,l,m,count)
    nodes,weights=roots_legendre(n)
    mismatch=0.
    for index,row in enumerate(data):
        i,j=divmod(index,l*m)
        a,b=divmod(j,m)
        t=.5*(1+nodes[i])
        angle=np.pi*(a+.5)/l
        psi=np.pi*(b+.5)/m*(.5 if count<=4 else 1.)
        if same:
            phi1=angle/9
            phi2=psi-11*phi1
            coords=[t,1-t]
        else:
            phi2=(angle+psi-np.pi)/21
            phi1=10*phi2-angle
            coords=[1-t,t]
        z=np.sqrt(coords)*np.exp(1j*np.array([phi1,phi2]))
        gamma=10*(phi1 if same else phi2)
        rotate=np.array([[0,np.cos(gamma),-np.sin(gamma)],
                         [0,np.sin(gamma),np.cos(gamma)],[1,0,0]])
        actual=row[1:].reshape(7,3)@rotate
        target=profiles(z,same)
        target[count:]=0.
        need(abs(row[0]-weights[i]/(2*l*m))<1e-14,'weight')
        mismatch=max(mismatch,np.max(abs(actual-target)))
    return mismatch


if __name__=='__main__':
    spec=importlib.util.spec_from_file_location('release',Path(__file__).with_name('release.py'))
    release=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(release)
    rng=np.random.default_rng(112)
    for same in (True,False):
        samples=rng.normal(size=(100,2))+1j*rng.normal(size=(100,2))
        c,v=np.max([geometry(same,z/np.linalg.norm(z)) for z in samples],axis=0)
        p=max(compare_grid(release,same,n) for n in (2,4,7))
        print('coincident' if same else 'disjoint','grid',p,'curl',c,'divergence',v)
        need(p<1e-11 and max(c,v)<1e-7,'basis check')
