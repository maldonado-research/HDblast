# A constant magnetic field parallel to the electric impulse

**In a homogeneous patch, for any constant parallel magnetic strength, the Dirac modes in a finite momentum range retain at least 93% of a reference count at the trial impulse.** The electric field can reverse repeatedly. The reference uses a constant electric field with the same net impulse spread over the full deadline. It is neither an integral over the actual pulse nor a hypothesis about a local creation rate.

In conformal units take $T\le T_*=906000$, $R=|\Delta A|=.033T_*=29898$, charge magnitude $q=.303$ and $|m(\eta)|\le\mu=.28612$. Start in the instantaneous negative-energy subspace. Write $C$ for the final instantaneous count of both charges in units $\Omega_0^3/q^2$, and $D$ for energy above the instantaneous filled sea in units $\Omega_0^4/q^2$. Both are comoving densities. Set $b=|q B_{\rm com}|/\Omega_0^2$ and $\lambda=\pi T_*/R$. For $s>0$ define
$$
 H_b(s)=b\coth(bs),\qquad H_0(s)=1/s,\qquad
 C_*(b)=\frac{q^2 R}{2\pi^2}e^{-\lambda\mu^2}H_b(\lambda).
$$
Then
$$
 \boxed{C>.93 C_*(b),\qquad D>.34 R C_*(b)\ge .34 R C_*(0)>6.12.}
$$
Only crossing labels with initial and final longitudinal distances at least $.001 R$ and squared transverse energy increment at most $.09$ are needed. The result also holds for any larger set with the same nonnegative excitation convention. It makes no claim about ultraviolet subtraction or the charge current. The magnetic field is prescribed and contributes no magnetic energy to $D$. No assumption that a cosmological shell actually reaches this impulse is needed.

## Mode counting

Use the continuum longitudinal momentum $k$ and spatially uniform parallel fields in a flat patch. The magnetic field is constant in comoving units. In the Dirac Hamiltonian the transverse part $H_\perp=\alpha_x\Pi_x+\alpha_y\Pi_y$ anticommutes with the mass matrix and $\alpha_z$. Its square is the transverse oscillator minus the signed spin term, giving eigenvalues $u=2bn$ for integers $n\ge0$. Each orbital level supplies $b/(2\pi)$ guiding centers per transverse area in dimensionless units, from the flux through the area divided by $2\pi$. For $n=0$ the oscillator ground state allows one spin orientation. For $n\ge1$ two adjacent oscillator indices give the same squared energy with opposite spins.

In each positive-$n$ subspace the three anticommuting matrices $\alpha_z,\beta,H_\perp/\sqrt{u}$ square to one. Diagonalizing their central product splits the four states into two time-independent Pauli blocks. The lowest level already has two states. Thus there are $g_n=2-\delta_{n0}$ two-state systems per orbital label. Each has longitudinal coefficient $k+A(\eta)$ and squared off-diagonal coupling $m(\eta)^2+u$. This reduction allows a time-varying real mass. A block with positive-energy probability $p$ contributes mean charge-carrier count $2p$ and excitation energy $2\omega p$ where $\omega$ is the final frequency.

Including longitudinal measure $dk/(2\pi)$ gives weight $q^2/(2\pi^2)$ times $dk$ and the level operation
$$
 \mathcal L_b F=b\sum_{n\ge0}g_n F(2bn),\qquad
 \mathcal L_0 F=\int_0^\infty F(u)\,du .
$$
The latter follows from the two spins in the plane with $u=\ell^2$. At constant mass $\mu$ and net field $R/T_*$, $C_*(b)$ is twice the usual constant-field mean **pair** rate times $T_*$ with the stated units. See [Sheng et al., Eq. 114](https://arxiv.org/abs/1812.01146). The induced current involves further physical information, as in [Domcke, Ema and Mukaida, Secs. 2–4](https://arxiv.org/abs/1910.01205).

## A crossing window

Orient the impulse positively and put $x=k+A(T)$, so the incoming longitudinal coefficient is $x-R$. Restrict to $\delta R\le x\le(1-\delta)R$ with $\delta=.001$, $f=1-2\delta$ and window length $L=fR$. Let $a$ be the diagonal transmission amplitude in the fixed Pauli basis. The [trace inequality](scattering.md) gives
$$
 \int -\log |a|^2\,dx\le\pi T_*(\mu^2+u).
$$
By the geometric mean inequality, for $z=\mu^2+u$ and $c=\lambda/(2f)$,
$$
 \|a\|_2\ge\sqrt{L}\,e^{-cz},\qquad
 \|\sqrt{x}\,a\|_2\ge\sqrt{LR/\mathrm e}\,e^{-cz}.
$$
The geometric mean of $x$ on the trimmed interval is at least its full-interval value $R/\mathrm e$, since $\log[x(R-x)]$ rises from either edge to the center.

At each endpoint the angle of the instantaneous eigenspinor from the desired basis state, up to phase, is at most half the arctangent of transverse gap divided by longitudinal distance. The chord is no longer than this angle. By unitarity, $\big|\sqrt p-|a|\big|$ is therefore bounded by
$$
 E(x)=\frac{\sqrt z}{2}\left(\frac1x+\frac1{R-x}\right).
$$
Direct integration gives $\|E\|_2^2=Lz h_0^2$ and by symmetry $\|\sqrt x E\|_2^2=RLz h_0^2/2$, where
$$
 h_0^2=
 \frac{(1/\delta-1/(1-\delta))/2+\log((1-\delta)/\delta)}{fR^2}
 <h^2,\qquad h=.000754.
$$
Use the reverse triangle inequality, $\omega\ge x$ and $[w]_+=\max(w,0)$. Then
$$
 C\ge\frac{q^2 L}{2\pi^2}\mathcal L_b F,\quad
 D\ge\frac{q^2 LR}{2\pi^2}\mathcal L_b G,\quad
 F(u)=[e^{-cz}-h\sqrt z]_+^2,\quad
 G(u)=[e^{-cz}/\sqrt{\mathrm e}-h\sqrt{z/2}]_+^2 .
$$
Both kernels vanish for $u\ge .09$. Each is convex in $u$ since $e^{-cz}$ and $-\sqrt z$ are convex and the positive-part square is convex nondecreasing. The level operation at $b>0$ is exactly the composite trapezoid rule with spacing $2b$. Hence each of these lower estimates is at least its zero-field integral. This compares bounds. It does not assert a monotone change of the actual occupation.

## Uniform comparison with the reference

For $\alpha,\beta>0$, the kernel $[\alpha e^{-cz}-\beta h\sqrt z]_+^2$ is bounded below by
$$
 \alpha^2 e^{-2cz}-2\alpha\beta h\left(\mu+\frac{u}{2\mu}\right)e^{-cz}.
$$
This uses a tangent above the square root. Outside the support the right side is nonpositive. The level operation on $e^{-su}$ gives $H_b(s)$, and that on $u e^{-su}$ gives $-H_b'(s)$. For all $b\ge0$,
$$
 \frac{-H_b'(c)}{H_b(c)}\le\frac1c,\qquad
 \frac{H_b(2c)}{H_b(\lambda)}\ge f,\qquad
 \frac{H_b(c)}{H_b(\lambda)}\le 2f .
$$
The first follows from $\sinh(2bc)\ge 2bc$. The others follow because $sH_b(s)$ is nondecreasing and $c<\lambda<2c$. Consequently
$$
 \frac{C}{C_*}\ge P-J,\qquad
 \frac{D}{R C_*}\ge P/\mathrm e-J/\sqrt{2\mathrm e},
$$
$$
 P=f^2e^{-(2c-\lambda)\mu^2}>.98056,\qquad
 J=4f^2h\left(\mu+\frac1{2\mu c}\right)e^{(\lambda-c)\mu^2}<.04738 .
$$
The [rational checks](levels.py) verify the rounded bounds. The same comparison for any fixed positive $R/T_*$ approaches a count ratio of at least one in the long-duration limit as $\delta\to0$ and $R^2\delta\to\infty$, allowing the transverse range to grow to cover the positive kernel. The energy comparison then gives at least $1/\mathrm e$ in units $R C_*$. Neither statement determines when the energy was acquired.

## A spatial energy bound

The energy comparison also applies to an average over independent homogeneous regions with different local impulses $I$ and $\langle I^2\rangle=R^2$. Require the same transverse band and the trimmed local crossing window at each point. The electric axis in each region stays fixed. With $w=I^2$, $a=cRz$ and $d=hR\sqrt{\mathrm e z/2}$, the local energy bound on this band is $q^2 f/(2\pi^2\mathrm e)$ times the level operation on
$$
 J(w,u)=[\sqrt w e^{-a/\sqrt w}-d]_+^2,\qquad J(0,u)=0 .
$$
Indeed the local endpoint factor scales as $hR/I$. For $w>0$ the derivative
$$
 J_w=e^{-a/\sqrt w}(1+a/\sqrt w)
       [e^{-a/\sqrt w}-d/\sqrt w]_+
$$
is a product of nonnegative increasing factors in $w$. For a common $b$ across regions, Jensen at each $u\le .09$ therefore gives $\langle D\rangle>.34R C_*(b)$, including $b=0$.

Even if each region has its own time-independent $b$, the lower bound $\langle D\rangle>6.12$ persists. For $w\le R^2$, use $J(w,u)$, convex in $u$ and zero beyond the band. For $w>R^2$ use the lower tangent
$$
 J(R^2,u)+(w-R^2)J_w(R^2,u).
$$
It also vanishes beyond the band and is convex in $u$. Indeed $a/R=cz>1$, so $(1+cz)e^{-cz}$ is convex decreasing there. The other factor of $J_w(R^2,u)$ is also convex decreasing, and the product of nonnegative convex decreasing functions is convex. In either case the local trapezoid sum dominates the corresponding integral. The chosen integrand is at least the displayed tangent for every $w$, so after spatial averaging the term linear in $w-R^2$ cancels. This gives the zero-field integral at $R$ and the claimed bound. This argument concerns energy alone and assumes no transfer of particles between regions.

## Numerical illustration

These are approximate evaluations of the kernel bounds before the uniform simplification, with a midpoint integral at zero magnetic field. No Dirac history is fitted to these numbers.

| $b$ | $C_*$ | Count lower estimate | Energy lower estimate |
|---:|---:|---:|---:|
| 0 | .00060241 | .00056380 | 6.154 |
| .001 | .00060422 | .00056557 | 6.173 |
| .01 | .00077427 | .00073130 | 7.993 |
| .033 | .00189959 | .00182289 | 19.973 |
| .1 | .00573489 | .00551471 | 60.438 |

A time-dependent or nonparallel magnetic field can mix these levels. A finite three-sphere need not have this momentum measure. The proof does not establish that the homogeneous continuum represents the full spatial shell.
