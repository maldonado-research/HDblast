"""Symbolic checks for transverse waves. Run with Python 3.12 and SymPy."""
from sympy import Matrix, symbols, diff, sqrt, factor, eye


def zero(value):
    assert factor(value) == 0, factor(value)


def wedge(x,y):
    return x[0]*y[1]-x[1]*y[0]


# The scalar pair in the lab frame is W N + z X, where X has unit norm
# at the point under consideration. Restore X.X for other normalizations.
V,kappa,alpha = symbols('V kappa alpha')
W,B,D,z = [Matrix(symbols(t+'1 '+t+'2')) for t in 'wbdz']
# Absorb the rotation of the material frame into B,D.
N = Matrix([sqrt(1-alpha**2),alpha])
Phi = W.row_join(z)
d = Phi - D*N.T
x = B.dot(d*N)/V
potential = V*(1-x+x**4)+kappa*(d.T*d).trace()/2
origin = {alpha:0,z[0]:0,z[1]:0}
x0 = B.dot(W-D)/V
L = (1-4*x0**3)*B+kappa*D
F = Matrix([-diff(potential,w).subs(origin) for w in W])
for comp in F+kappa*W-L:
    zero(comp)
variables = [alpha,*z]
hessian = Matrix([[diff(potential,u,v).subs(origin) for v in variables] for u in variables])
wanted = Matrix([[W.dot(L)]]).row_join(-L.T).col_join((-L).row_join(kappa*eye(2)))
for u in variables:
    zero(diff(potential,u).subs(origin))
for comp in hessian-wanted:
    zero(comp)
print('Projected texture torque, scalar force and mixed Hessian checked')

# Antisymmetric bilinear for two independent solutions with the same angular
# eigenvalue. Each matrix now indexes two solutions, one bulk component.
s,y,c,lap,L1,W1,b = symbols('s y c lap L W b')
a,ad,z0,q,z1,qr,zu = [Matrix(symbols(t+'1 '+t+'2')) for t in ('a','d','z','q','t','pr','zu')]
acc = -3*y/s*ad-lap/s**2*a+L1*(z0-W1*a)/c
surface = c*(3*s*s*y*wedge(a,ad)+s**3*wedge(a,acc))
source_force=L1*a-kappa*z0
source_du=source_force+b*q
source_boundary=s**3*wedge(z0,(b-y)*q-source_du+y*q)
zero(surface-source_boundary)
R,h,sigma,C,eta=symbols('R h sigma C eta')
S=Matrix(symbols('S1 S2'))
H1=C*R*(sigma-h)
q1=eta*S/(R*(sigma+h))
du1=(C*S+H1*q1)/2
outer=R**3*wedge(z1,H1*q1-du1+C*R*h*q1)
zero(outer+C*R**3*(1-eta)/2*wedge(z1,S))
r,H,Hr,A,mu=symbols('r H Hr A mu')
qu=(H*qr+(Hr+3*H/r)*q-3*zu/r-A*mu*z0/r**2)/2
# B_u and G_r from the product rule, using ∂_r Z_u = ∂_u Z_r
Bu=r**3*(wedge(zu,q)+wedge(z0,qu))
Gr=(3*r**2*wedge(z0,H*q-zu)+r**3*
    (wedge(q,H*q-zu)+wedge(z0,Hr*q+H*qr-qu)))
zero(Bu-Gr)
print('Bulk transport, moving source cancellation and receiver leakage checked')
