"""Check finite-angle source identities by differentiating the full two-pattern potential."""
from sympy import Matrix, symbols, diff, sin, cos, trigsimp, factor


def zero(v):
    assert trigsimp(factor(v)) == 0


def wedge(x,y):
    return x[0]*y[1]-x[1]*y[0]


# Work in the copy frame co-rotating with theta. The partial derivative in theta
# at fixed lab fields rotates each column of the trace by -dtheta in copy space.
W = Matrix(2,2,symbols('a b f g'))
B,D = [Matrix(symbols(t+'1 '+t+'2')) for t in ['B','D']]
k,V,r = symbols('k V r')
z = symbols('z')
u = Matrix([cos(z),sin(z)])
t = u.diff(z)
M = W-D*u.T
x = B.dot(M*u)/V
def norm(a):
    return (a.T*a).trace()
# Treat the derivative of f(x) as an independent scalar r.
U = V*r*x + k*norm(M)/2
K = -r*B+k*D
expected=K*u.T-k*W
for i in range(2):
    for j in range(2):
        zero(diff(U,W[i,j])+expected[i,j])
zero(diff(U,z)+K.dot(W*t))
zero(k*(norm(M)-norm(W*u-D)-norm(W*t))/2)
zero(sum(wedge(W[:,j],expected[:,j]) for j in range(2))-wedge(W*u,K))
print('Finite-angle potential, gradient, texture and phase torques checked')

# Energy ledger uses the actual U and U_chi, not the surrogate linear in x.
c,lam,mu,s,y,p,I,Q,w,U0,Uc,J = symbols('c lam mu s y p I Q w U0 Uc J')
G=c*(lam*u[0]**2+mu*u[1]**2)/(2*s**2)
T=(p**2+Q**2/I+c*w**2)/2
E=T+G+U0
pressure=T-G/3-U0
pdot=-3*y*p/s-Uc
Qdot=-3*y*Q/s-wedge(W*u,K)
wdot=-3*y*w/s+(lam-mu)*u[0]*u[1]/s**2+K.dot(W*t)/c
Udot=Uc*p+wedge(W*u,K)*Q/I-J-K.dot(W*t)*w
Edot=p*pdot+Q*Qdot/I+c*w*wdot+diff(G,s)*y+diff(G,z)*w+Udot
zero(Edot+3*y*(E+pressure)/s+J)
print('Finite-angle local work and energy identity checked')
