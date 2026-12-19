"""Independent coordinate check of the local source equations. Requires SymPy."""
from functools import cache
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")

t,r,chi,theta,phi = x = s.symbols("t r chi theta phi", positive=True)
N = s.Function("N")(t,r)
b = s.Function("b")(t,r)
g = (-N**2,b**-2,r**2,r**2*s.sin(chi)**2,
     r**2*s.sin(chi)**2*s.sin(theta)**2)
axes = range(5)


@cache
def connection(k,i,j):
    def metric(u,v):
        return g[u] if u == v else s.S.Zero
    return (metric(k,i).diff(x[j])+metric(k,j).diff(x[i])
            -metric(i,j).diff(x[k]))/(2*g[k])


@cache
def ricci(i,j):
    return s.simplify(sum(
        connection(k,i,j).diff(x[k])-connection(k,i,k).diff(x[j])
        +sum(connection(k,i,j)*connection(l,k,l)
             -connection(k,i,l)*connection(l,j,k) for l in axes)
        for k in axes))


scalar = sum(ricci(i,i)/g[i] for i in axes)
Grr = s.simplify(ricci(1,1)/g[1]-scalar/2)
Gtr = ricci(0,1)
Ktime = connection(1,0,0)/(b*N**2)
Kangle = -connection(1,2,2)/(b*r**2)
assert s.simplify(Ktime-b*N.diff(r)/N) == 0
assert s.simplify(Kangle-b/r) == 0
assert s.simplify(Grr-3*b*Ktime/r-3*(b*b-1)/r**2) == 0
assert s.simplify(Gtr+3*b.diff(t)/(r*b)) == 0

# Work in the exterior coordinates, then evaluate their one-sided limits.
A = s.sqrt(1+r*r)
sigma,p,V = s.symbols("Sigma p V",real=True)
kplus = r/A+6*p+4*sigma
bplus = A-2*r*sigma
assert s.simplify((bplus-A)/r+2*sigma) == 0
assert s.simplify((kplus-r/A+2*(bplus-A)/r)/6-p) == 0
Tnn = (Grr-6)/6
at_shell = Tnn.subs(N.diff(r),N*kplus/b).subs(b,bplus)
assert s.simplify(at_shell-3*bplus*p/r+2*sigma**2+r*sigma/A) == 0
f = sigma*(3*A/r-r/A-8*sigma)
assert s.simplify(at_shell.subs(p,sigma-2*V)-f+6*bplus*V/r) == 0
J = -b*Gtr/(6*N)
assert s.simplify(J-b.diff(t)/(2*r*N)) == 0
print("Radial and mixed Einstein components and both source junctions passed")
