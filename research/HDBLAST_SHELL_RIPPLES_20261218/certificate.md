# An interval proof for the quadrupole

[Vacuum equations](vacuum.md) · [Sign test](enclose.py) · [Shear test](shear.py)

**Claim.** Fix the static two-vacuum geometry, perfect fluid and boundary conditions of [the derivation](vacuum.md), including $e=9/5$ and $(\mu_-,\mu_+)=(0,8)$. For each slope $C\in[0,1]$ there is a nontrivial growing scalar mode at $\ell=2$ with real proper-time exponent $0.6207356933<s<4$. For $C=1$ there is such a mode in $(0.6207356933,0.6207356935)$ with nonzero curvature shear on the shell.

## Why the signs suffice

With the endpoint normalization in the derivation, the determinant $\mathcal D$ is continuous in $s>0$. Its last row alone depends on $C$ and that dependence is affine. Multilinearity therefore gives exactly

$$
 \mathcal D(s,C)=(1-C)\mathcal D(s,0)+C\mathcal D(s,1).
$$

Here are outward bounds rounded further for readability.

| $s$ | $\mathcal D(s,0)$ | $\mathcal D(s,1)$ |
|---:|---:|---:|
| 0.6207356933 | (7.621, 7.622) | (8.51, 8.52) × 10⁻¹¹ |
| 0.6207356935 | (7.621, 7.622) | (−1.047, −1.046) × 10⁻¹⁰ |
| 4 | (−479, −478) | (−4141, −4140) |

Thus the first and last rows have opposite signs for every slope in the interval. The first two rows give a much tighter sign change for slope one. The intermediate value theorem suffices. We do not need the rate to be monotone in stiffness or a unique root. The argument also works pointwise for a continuous real effective slope $C(s)\in[0,1]$ on this range **if** the entire response enters only through the same last row and the internal variables can be reconstructed without singularities. Independent stresses, surface inertia beyond the assumed fluid or outgoing flux would require fresh matching.

## Bounds on the endpoint solutions

Use $L=8$. Map the center to $t=0$ by $t=(r/e)^2$, and the conformal boundary to $t=0$ by $t=(e/r)^2$. On both sides the shell is at $t=1$. Factor out the regular power by writing $(\psi,X)^\mathsf{T}=tZ$. Take $w_t=1$ inside and $w_t=t$ outside. Define

$$
 Q=w_t f C_0,\qquad B=Q(\epsilon M/2-I),\qquad
 t Q\,dZ/dt=B Z,\quad
 \epsilon=\begin{cases}1&\text{inside},\\-1&\text{outside}.\end{cases}
$$

The matrix $M$ is from [the radial equations](vacuum.md). Here $Q$ and $B$ are polynomials and $Q>0$ on the entire interval, including both endpoints. At zero the eigenvalues of $B_0/Q_0$ are $0,-3$ inside and $0,-1$ outside. Start the regular solution at $(1,1)^\mathsf{T}$ inside and $(1,5(1+P)/(1+3P))^\mathsf{T}$ outside. These are null vectors of the corresponding $B_0$.

For a step from $x$ write $t=x+hz$. Start with $h=1/32$. Subsequent steps take $h=\min(x/7,1-x)$. Substitute into the polynomials. On the first step solve $z Q Z_z=B Z$. On ordinary steps replace $Q$ by $tQ$ and $B$ by $hB$ to solve $Q Z_z=B Z$. Put $d=0$ for the first step and $d=1$ otherwise. Expanding in powers of $z$ gives

$$
 \left(n Q_0 I-(1-d)B_0\right)Z_n
 =\sum_{j=1}^{\min(n,m)}
 \left(B_{j-d}-(n-j)Q_j I\right)Z_{n-j},
 \qquad m=\max(\deg Q,\deg B+d).
$$

Missing coefficients vanish. The code solves through $N=80$ and verifies at every step, with $\rho=3/5$ and the maximum row-sum norm,

$$
 \sum_{j=1}^m\left(|Q_j|+\|B_{j-d}\|_\infty/(N+1)\right)\rho^{-j}
 < Q_0-(1-d)\|B_0\|_\infty/(N+1).
$$

For $n>N$ divide the recurrence by $n$ and use the reverse triangle inequality on the left. If $A$ bounds the last $m$ computed coefficient norms, they already satisfy $\|Z_i\|_\infty\le A\rho^{i-N}$ for $N-m<i\le N$. Induction using the displayed inequality proves this for every later coefficient. Hence the series converges past $z=1$ and the omitted sum in each component there has magnitude at most $A\rho/(1-\rho)$. Add that interval **before** starting the next step. This controls truncation without a convergence assumption inferred from sampled refinements.

Rational polynomial data use exact fractions. All solution intervals have integer endpoints scaled by $10^{65}$. Multiplication and reciprocal use directed floor and ceiling, positive divisors are checked and square roots use integer square roots with an upper increment. The sign tests use the unformatted integers. Run both checks with assertions enabled.

~~~sh
python3 -I -B enclose.py
python3 -I -B shear.py
~~~

## Does the mode bend the shell?

The second program bounds the first two columns of the induced metric conditions over the **whole narrow bracket**. Each coefficient of $B$ is affine in $s^2$ and $Q$ is independent of $s$. The exterior starting ratio decreases in $s^2$. The interval hulls of the two endpoints therefore enclose the inputs. Propagate them with the same tail proof, including interval inversions. The resulting two-by-two minor obeys

$$
 -2.382859 < \phi_-\psi_+-\phi_+\psi_- < -2.382835 .
$$

At a zero of the full determinant a vanishing displacement would now force both bulk amplitudes to vanish. Thus $\xi\ne0$ in the fixed scalar gauge. On either face the trace-free spatial perturbation of the mixed extrinsic curvature in the fluid frame is

$$
 -\frac{\xi}{e^2}\left(\nabla_\Omega^i\nabla^\Omega_j Y\right)^{\rm TF}.
$$

At first order a boost of the unperturbed diagonal curvature adds no spatial trace-free part. The harmonic Hessian is nonzero in this sector. Indeed on a unit three-sphere the integrated squared norm of its trace-free part is $2L(L-3)/3$ times the integrated squared harmonic, by integration by parts using $\mathrm{Ric}=2g$. Background shear vanishes, so the perturbed shear is invariant under a first-order gauge change. This gives a physical deformation within linear theory.

The interval result concerns these equations and boundary conditions. It makes no assertion about data, microscopic material properties, nonlinear breakup, or the growth accumulated during a finite emission episode.
