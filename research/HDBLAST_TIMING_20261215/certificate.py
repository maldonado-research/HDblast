"""Enclose the moments defining a pair of sources with equal conversion. See README.md."""
from mpmath import mp,iv
mp.dps=110
iv.dps=135
F=iv.mpf
pi=iv.pi
a=F(1)/200
width=F(83)/100
b=a+width
m=F(21)/25
v=iv.sqrt(F(2499)/2500)

def legendre(n,x):
    u,w=F(0),F(1)
    for k in range(1,n+1):
        u,w=w,((2*k-1)*x*w-(k-1)*u)/k
    return w,u

def gauss(n):
    # Roots are only guesses until all n disjoint sign changes are checked.
    roots=mp.gauss_quadrature(n,"legendre")[0]
    out=[]
    last=F(-1)
    for a0 in roots:
        p=F(str(a0))
        lo,hi=p-F('1e-72'),p+F('1e-72')
        assert last<lo and hi<1
        assert legendre(n,lo)[0]*legendre(n,hi)[0]<0
        t=F([lo.a,hi.b])
        lower=legendre(n,t)[1]
        weight=2*(1-t**2)/(n*lower)**2
        assert 0<weight<1
        out.append((t,weight))
        last=hi
    return out

eta=F(1)/10**8
r=F(21)/50
h=F(83)/200
q=8
pm=F([-1,1])
assert abs(a-(r-h))<F('1e-110')
assert abs(b-(r+h))<F('1e-110')

def polynomials(x):
    w=(1-x**2)**2
    return [w,w*x**2,w*(x**3-x/3),w*(x**5-5*x/33)]

def moment_bounds(n=112):
    # First coordinate is sqrt(K/d). The second is signed final momentum
    # as a fraction of the largest kinematically allowed magnitude.
    grid=gauss(n)
    center=(iv.sqrt(b)+iv.sqrt(a))/2
    radius=(iv.sqrt(b)-iv.sqrt(a))/2
    count=[F(0) for _ in range(4)]
    shift=[F(0) for _ in range(4)]
    for t0,wt in grid:
        t=center+radius*t0
        y=t**2
        D=1+y
        root=iv.sqrt(D)
        p=polynomials((y-r)/h)
        count_int=F(0)
        shift_int=F(0)
        for z,wz in grid:
            sigma=D*(1-z**2)
            arg=4*iv.sqrt(2*m)*(t-root*z)
            H=iv.sin(arg)/(2*arg*(1-(arg/pi)**2))
            integral=wz*(sigma+v)*H**2
            count_int+=integral
            shift_int+=integral*(sigma-1)
        common=(m*q*q/pi)*root*radius*wt/h
        for j in range(4):
            count[j]+=common*count_int*p[j]
            shift[j]+=common*shift_int*p[j]
    err=64*iv.exp(110)/2**(2*n)
    assert err < F('1e-11')
    return [u+err*pm for u in count],[u+err*pm for u in shift]

def neumann(n=2048):
    # Both normalized errors obey this estimate on y < 1.
    residues=[F(0) for _ in range(4)]
    for j in range(n):
        x=F([2*j-n,2*j+2-n])/n
        y=r+h*x
        assert y>0 and y<1
        D=1+y
        u=iv.sqrt(2*y/m)
        Y=iv.sqrt(2*m*D)*(2*D/3+v)/(2*pi)
        Z=iv.sqrt(2*m*(4-D))*(D+v+(4-D)/3)/(2*pi)
        B=eta*(q*q/4)*(Y+Z)/u
        assert B<F('.00002')
        bound=2*Y*(q*q/4)/u*((1-B)**(-2)-1)
        for k,p in enumerate(polynomials(x)):
            residues[k]+=abs(p)*bound*2/n
    return residues

def show(name,x):
    print(name,float(x.a),float(x.b))

def main():
    N,T=moment_bounds()
    errors=neumann()
    for j,e in enumerate(errors):
        show('Born N'+str(j),N[j])
        show('Born D'+str(j),T[j])
        show('remainder'+str(j),e)
        N[j]+=pm*e
        T[j]+=pm*e
    assert T[0]>0 and T[1]<0 and N[3]<0
    A=-T[0]/T[1]
    C=N[2]/N[3]
    J=T[2]-C*T[3]
    Z=F(16)/15+A*16/105
    P=(N[0]+A*N[1])/Z
    shift=20*J/Z
    ppm=10**6*(1-v)*shift/P
    for tag,x in [('A',A),('C',C),('J',J),('Z',Z),('N/eta',P),('D',shift),('ppm',ppm)]:
        show(tag,x)
    assert 27<A<29 and 1<C<F(6)/5
    assert F('28.28')<A<F('28.33') and F('1.1644')<C<F('1.1646')
    assert F('2.83e-5')<J<F('3.11e-5')
    assert F('6.515')<P<F('6.530')
    assert F('.00322')<ppm<F('.00355')
if __name__=='__main__':
    main()
