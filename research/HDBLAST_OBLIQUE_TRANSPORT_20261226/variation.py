"""First variations at zero obliquity. Python 3.12 standard library.
No finite-angle integration or fitted slopes. See variation.md for definitions.
"""
from math import sqrt

E = 1.8
A = sqrt(1+E**2)
B = 9/8
C = 2*A-1/A
OPEN = 3.671418026706
CLOSE = OPEN+1
Z0 = .40539201703575862


def state(z,m,Y):
    b = sqrt(A*A-m/E**2)
    L = 2*E*b*b*(A-b)*(4*b-C)
    Lm = (16*b*b-3*(4*A+C)*b+2*A*C)/E
    R = z**4*Y
    H = sqrt((B+R)**2-1-z*z+m*z**4)
    return b,L,Lm,R,H,B+R+H


def first(z,own):
    # At fixed t the receiver travels in vacuum during the delay.
    # With an age reset at actual first arrival, its initial radius instead shifts.
    b,L,_,_,H,x = state(z,8.,0.)
    D = (E/b)**2*(1/E-z)
    delay = D*x/z
    if own:
        dz,dm,dY,ds,dx = -delay*z*H,0.,0.,0.,delay*z*z*(1-16*z*z)
    else:
        dz,dm,dY,ds,dx = 0.,L*D,-L*D/(2*x),-b*D,0.
    return delay,(z,8.,0.,0.,0.,0.,0.,dz,dm,dY,ds,0.,0.,0.,dx)


def slopes(z,m,Y,dz,dm,dY):
    b,L,Lm,R,H,x = state(z,m,Y)
    dR = z**4*dY+4*z**3*Y*dz
    dH = ((B+R)*dR+(.5*z*dm+2*m*dz)*z**3-z*dz)/H
    return b,L,Lm,R,H,x,dR,dH,dH+dR


def rhs(row,window,lam):
    z,m,Y = row[:3]
    dz,dm,dY = row[7:10]
    b,L,Lm,_,H,x,_,dH,dx = slopes(z,m,Y,dz,dm,dY)
    q = (E/b)**2
    qv = -L/b**4
    k = z/x
    # dv is the perturbation of the rate of the radial mass label.
    dv = (dz-k*dx)/x+k*(lam-qv*(1/E-z))-q*z*H
    loss = L*k
    dloss = Lm*dm*k+L*dv
    gain = loss/(2*x)
    dc = -q*x*x
    dgain = (dloss*.5-gain*(dx+H*dc))/x
    Q = z**4*gain
    dQ = z**4*dgain+4*z**3*gain*dz
    db = -dm/(2*b*E**2)
    on = 1. if window else 0.
    # z, mass, yield, source proper time, flux integral, heat, work.
    # Then the same seven variations and a separate tangent equation for x.
    return (-H*z,-loss,gain,b*k,on*Q,on*z*gain,on*H*z*Y,
            -dH*z-H*dz,-dloss,dgain,db*k+b*(dv-lam*k),on*dQ,
            on*(dz*gain+z*dgain),on*((dH*z+H*dz)*Y+H*z*dY),
            -4*(x-B)*row[14]-2*z*dz-Q*dc)


def integrate(row,duration,n,window,lam):
    h = duration/n
    def add(u,f):
        return tuple(v+h*f*dv for v,dv in zip(row,u,strict=True))
    for _ in range(n):
        a = rhs(row,window,lam)
        b = rhs(add(a,.5),window,lam)
        c = rhs(add(b,.5),window,lam)
        d = rhs(add(c,1.),window,lam)
        row = tuple(v+h*(p+2*q+2*r+s)/6
                    for v,p,q,r,s in zip(row,a,b,c,d,strict=True))
    return row


def sample(row,lam):
    z,m,Y,t,Qint,heat,work = row[:7]
    dz,dm,dY,dt,dQint,dheat,dwork = row[7:14]
    b,_,_,R,H,x,dR,dH,dx = slopes(z,m,Y,dz,dm,dY)
    assert abs(dx-row[14]) < 1e-10
    fluxes = rhs(row,True,lam)
    c1 = -(E*x/b)**2
    redshift = b*z/x
    return dict(radius=(1/z,-dz/z**2),mass=(m,dm),Y=(Y,dY),source=(t,dt),
                density=(R,dR),H=(H,dH),
                frequency_ratio=(redshift,redshift*(dz/z-dm/(2*b*b*E**2)-(dx+H*c1)/x)),
                cosine=(1.,c1),flux=(fluxes[4],fluxes[11]),mean=(Qint,dQint),
                heat=(heat,dheat),work=(work,dwork),stored=(z*Y,dz*Y+z*dY))


def run(z,n,lam,own=False):
    delay,start = first(z,own)
    mid = integrate(start,OPEN,4*n,False,lam)
    last = integrate(mid,CLOSE-OPEN,n,True,lam)
    a,b = sample(mid,lam),sample(last,lam)
    for k in (0,1):
        assert abs(b['stored'][k]-a['stored'][k]-b['heat'][k]+b['work'][k]) < 2e-10
    return delay,a,b


def ratios(b):
    return tuple(b[key][1]/b[key][0] for key in ('mean','density'))


def shifted(a,b,offset):
    M,R = ratios(b)
    return (M+offset*(b['flux'][0]-a['flux'][0])/b['mean'][0],
            R+offset*(b['flux'][0]/b['density'][0]-4*b['H'][0]))


def equal_radius(a,b):
    offset = -b['radius'][1]/(b['radius'][0]*b['H'][0])
    return shifted(a,b,offset)


def verify(z,lam):
    delay,a,b = run(z,512,lam)
    _,aa,bb = run(z,256,lam)
    print('z0, lambda and first arrival shift',z,lam,delay)
    print('name, opening radial, variation, closing radial, variation')
    err = 0
    for name in a:
        l,r,ll,rr = a[name],b[name],aa[name],bb[name]
        print(name,*(f'{x:.14g}' for x in (*l,*r)))
        for x,y in zip((*l,*r),(*ll,*rr),strict=True):
            err = max(err,abs(x-y)/max(1e-5,abs(x)))
    print('maximum scaled difference',err)
    assert err<1e-8
    # Translate the two observations by the change in arrival time.
    common = ratios(b)
    _,pre,post = run(z,512,lam,True)
    own = ratios(post)
    translated = shifted(a,b,delay)
    assert max(abs(s-t) for s,t in zip(own,translated,strict=True)) < 1e-10
    aligned = equal_radius(a,b)
    check = equal_radius(pre,post)
    assert max(abs(s-t) for s,t in zip(aligned,check,strict=True)) < 1e-10
    print('relative slopes on radial clock',*common)
    print('relative slopes with clock reset',*own)
    print('relative slopes with radius matched',*aligned)
    return common,own,aligned


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    fixed,own0,rad0 = verify(Z0,0.)
    stiff,own1,rad1 = verify(Z0,1.)
    for row in (fixed,stiff):
        assert row[0]>1
    assert fixed[1]<0<stiff[1] and max(*own0,*own1)<0
    _,_,half = run(Z0,512,.5)
    for x,y,w in zip(fixed,stiff,ratios(half),strict=True):
        assert abs((x+y)*.5-w)<1e-10
    crossover = fixed[1]/(fixed[1]-stiff[1])
    det = fixed[0]*stiff[1]-stiff[0]*fixed[1]
    assert .1770 < crossover < .1772 and 1.198<det<1.199
    print('density crossover, determinant',crossover,det)
    crossover = rad0[1]/(rad0[1]-rad1[1])
    det = rad0[0]*rad1[1]-rad1[0]*rad0[1]
    assert rad0[0]>0 and rad1[0]>0 and rad0[1]<0<rad1[1] and det>1.
    print('fixed-radius crossover, determinant',crossover,det)
    print('Earlier convention with first radial reception at a=2')
    _,old,_ = verify(.5,1.)
    assert min(old)>0


if __name__=='__main__':
    main()
