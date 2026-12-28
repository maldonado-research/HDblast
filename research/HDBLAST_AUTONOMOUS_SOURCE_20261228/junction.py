"""Independent local identities for the moving shells. Run python3 -IB junction.py."""
from sympy import Matrix, cos, diff, factor, sin, symbols

if not __debug__:
    raise SystemExit("Enable assertions")


def check(name, *residuals):
    assert all(factor(z) == 0 for z in residuals), name
    print(name, "passed")


def pair(label):
    return Matrix(symbols(label+"1 "+label+"2"))


def cross(v, w):
    return v[0]*w[1]-v[1]*w[0]


r, a, h, b, y, m, mu, lam = symbols("r a h b y m mu lam")
au, ar, hu, hr = symbols("au ar hu hr")
psi, q, t = pair("W"), pair("q"), pair("t")  # trace, partial_r, partial_u
C = a*(b+y)  # d proper time / du
U, normal = Matrix([1/C, y]), Matrix([-1/C, b])
metric = Matrix([[-a**2*h, -a], [-a, 0]])
on_wall = {h: b**2-y**2}
check("Boundary frame", (U.dot(metric*U)+1).subs(on_wall),
      (normal.dot(metric*normal)-1).subs(on_wall), U.dot(metric*normal).subs(on_wall))

# Compute Gamma^r(U,U) directly from the two-dimensional metric.
dg = [metric.diff(a)*au + metric.diff(h)*hu,
      metric.diff(a)*ar + metric.diff(h)*hr]
inv = metric.inv()
gamma = sum(U[i]*U[j]*inv[1,k]*(dg[i][j,k]+dg[j][i,k]-dg[k][i,j])/2
            for i in range(2) for j in range(2) for k in range(2))
v, F = t/C+y*q, t/C-b*q
J = F.dot(v)
P = (v.dot(v)+F.dot(F)-mu)/2  # mu = lambda |psi|^2/r^2
mr, mt = 2*r**3*(h*q.dot(q)+mu), 4*r**3*(h*q-t/a).dot(t)
constraints = {ar:2*a*r*q.dot(q), hu:-mt/r**2, hr:2*r+2*m/r**3-mr/r**2}
check("Normal acceleration and moving mass flux",
      (gamma.subs(constraints)-r-m/r**3-2*r*P).subs(on_wall),
      ((mt/C+y*mr)+4*r**3*(b*J+y*P)).subs(on_wall))

# Dot means d/d proper time.  A is the AdS core normal radius derivative.
A, s, p, j, load = symbols("A Sigma p J P")
acc = A*((3*b*p/r-load)/s-2*s)-r
shell_mass = r**2*(A**2-b**2)
jump = {b:A-2*r*s}
dA = y*(acc+r)/A
ds = -j-3*y*(s+p)/r
db = dA-2*y*s-2*r*ds
dm = 2*y*shell_mass/r+2*r**2*(A*dA-b*db)
check("Source temporal Israel jump and differentiated angular jump",
      ((acc+r+shell_mass/r**3+2*r*load)/b-(acc+r)/A-4*s-6*p).subs(jump),
      (dm+4*r**3*(b*j+y*load)).subs(jump))

# Receiver: y=r k, b=r sigma_w and sigma_w = constant + rho.
k, rho, wall = symbols("k rho wall")
drho = 2*j-4*k*rho
dk = 1/r**2-2*m/r**4-4*wall*rho-2*load
dwallmass = -4*r**4*(wall*j+k*load)
check("Receiver angular constraint derivative and radiation work",
      2*k*dk-2*wall*drho-2*k/r**2-dwallmass/r**4+4*k*m/r**4,
      r**3*drho+3*k*r**3*rho-2*r**3*j+k*r**3*rho)

# Verify material derivatives for arbitrary clock-dependent V, D and B.
V, dV, theta, spring = symbols("V dV theta spring")
D, B, dD, dB = pair("D"), pair("B"), pair("dD"), pair("dB")
rot = Matrix([[cos(theta), -sin(theta)], [sin(theta), cos(theta)]])
d = rot.T*psi-D
z = d.dot(B)/V
f, df = 1-z+z**4, -1+4*z**3
pot = V*f+spring*d.dot(d)/2
force = -rot*(df*B+spring*d)
clock = (f-z*df)*dV+df*(dB.dot(d)-B.dot(dD))-spring*d.dot(dD)
deriv = sum(diff(pot,x)*dx for x,dx in zip([V,*B,*D],[dV,*dB,*dD]))
check("Material derivatives and torque", deriv-clock, diff(pot,theta)-cross(psi,force),
      *(diff(pot,psi[i])+force[i] for i in range(2)))

# Source energy, with area proportional to r^3 and texture energy G ~ r^-2.
pc, Q, I, G, potential, cforce, torque = symbols("pc Q I G potential cforce torque")
density = (pc**2+Q**2/I)/2+potential+G
pressure = density-2*potential-4*G/3
dpot = pc*cforce+(Q/I)*torque-j
ddensity = pc*(-3*y*pc/r-cforce)+Q/I*(-3*y*Q/r-torque)+dpot-2*y*G/r
check("Local material energy", ddensity+3*y*(density+pressure)/r+j)

# Klein-Gordon equation as a local charge divergence, including moving endpoints.
H, Hr = symbols("H Hr")
qr = pair("qr")
qt = (H*qr+(Hr+3*H/r)*q-3*t/r-a*lam*psi/r**2)/2
bulk = r**3*cross(psi,q)
flux = r**3*cross(psi,H*q-t)
du_bulk = r**3*(cross(t,q)+cross(psi,qt))
dr_flux = 3*flux/r+r**3*(cross(q,H*q-t)+cross(psi,Hr*q+H*qr-qt))
check("Noether current and moving boundary term", du_bulk-dr_flux,
      (flux+C*y*bulk+C*r**3*cross(psi,F)).subs(H,a*(b**2-y**2)))
