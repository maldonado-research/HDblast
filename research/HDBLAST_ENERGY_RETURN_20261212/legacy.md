# How much work can the original charges give back?

The distribution of canonical momenta of the original charges almost determine the maximum work they can return. The timing still depends on the shell and the wave. We first derive a bound for conserved, collisionless cohorts with fixed transverse momenta. It applies to the original charges even if additional charges affect the wave, provided the original cohorts remain intact. We then test the calculation by switching off further creation at the first electric zero after the positive peak. This switch defines a control experiment.

## The energy minimum predicts a current zero

Use the [Cloud 8 conventions](https://doi.org/10.5281/zenodo.25137494). Subscript 0 here denotes the first post-peak zero, with $y_0=0$ exactly. Each incoming row contains $A_i,y_i,w_i$ with $w_i$ counting **both** charges. For $d_i=A-A_i$, $\ell_i^2=y_i z/\pi$ and $z$ distributed with density $e^{-z}$ on $[0,\infty)$, set

$$
\omega_i^2=d_i^2+\mu^2\alpha^2+\ell_i^2,\quad
D(A,\alpha)=\sum_i w_i\langle\omega_i\rangle,\quad
J=\partial_A D,\quad M=\partial_\alpha D .
$$

At fixed $\alpha>0$ and $\mu>0$ the energy is strictly convex in $A$,

$$
\partial_A J=\sum_i w_i
 \left\langle\frac{\mu^2\alpha^2+\ell_i^2}{\omega_i^3}\right\rangle>0.
$$

The current switches sign between the smallest and largest birth labels. Thus there is one minimizing label $A_{\min}(\alpha)$ at each radius. Implicit differentiation gives

$$
\frac{dA_{\min}}{d\alpha}
=\frac{\mu^2\alpha\sum_i w_i\langle d_i/\omega_i^3\rangle}{\partial_A J},
\qquad
\left|\frac{dA_{\min}}{d\alpha}\right|
\le\frac{\max_i A_i-\min_i A_i}{\alpha}.
$$

The bound follows by dropping $\ell_i^2$ in the positive denominator and using the span of labels for $|d_i|$. A trajectory can in principle cross this moving minimum more than once.

Let $I=\int J\,dA$ denote signed electric work on the original charges, $C=\int M\,d\alpha$ their mass work and $P=\sum_i w_i$. Define a prediction from the initial state alone,

$$
D_{\min,0}=\min_A D(A,\alpha_0),\qquad f_{\rm stat}=1-\frac{D_{\min,0}}{D_0}.
$$

Suppose $\alpha$ is nonincreasing and drops by at most $\Delta$. Since $0\le M\le\mu P$, both $C$ and $\min_A D(A,\alpha)-D_{\min,0}$ lie in $[-\mu P\Delta,0]$. The second bound follows by applying the same Lipschitz estimate to every $A$ before minimizing. Now $D-D_0=I+C$ gives

$$
\boxed{-I/D_0\le f_{\rm stat}+\delta,\qquad
       \left|-I/D_0-f_{\rm stat}\right|\le\delta\ \text{when }J=0,\qquad
       \delta=\mu P\Delta/D_0.}
$$

The second estimate uses the difference of two numbers in the same interval. If $A$ decreases and $J$ crosses from positive to negative, this crossing locally maximizes the returned work. The estimate concerns the **old conduction current**. A zero of the electric field, of the total current including later births or of $dD/ds$ can occur at other times.

For the stored incoming rows, choosing $\Delta=2.5\times10^{-6}$ gives the following values. The two control calculations show radius drops of $2.1120\times10^{-6}$ and $2.2531\times10^{-6}$.

| Pulse | $A_{\min}(\alpha_0)$ | $D_{\min,0}$ | $f_{\rm stat}$ | $\delta$ |
|---|---:|---:|---:|---:|
| 0 | 716.67092356 | 0.0002839555221 | 0.88342994454 | $1.066\times10^{-9}$ |
| 1 | 717.74793759 | 0.0002837876464 | 0.88503564672 | $1.050\times10^{-9}$ |

These digits describe the supplied discrete populations. The bound limits sensitivity to the radius history only. It excludes uncertainties in the incoming distribution, particle model and numerical integration. The [weighted median bound](pressure.md) needs no small excursion assumption for the energy floor. Its work ceilings exceed these central predictions by about four millionths of $D_0$ in work units.

A tighter estimate follows from the [pressure deficit bound](pressure.md). For the original charges $0\le\alpha M=D-P_L-2P_T\le D-Q\le B_o$, where $Q=P_L-P_T$. Integrating $B_o/\alpha$ in place of $\mu P$ gives

$$
\delta_{\rm pressure}=\frac{B_o}{D_0}\log\frac{\alpha_0}{\alpha_0-\Delta}
<2.2\times10^{-11}
$$

for these inputs and the same $\Delta$. This theoretical width is smaller than the residual of the numerical work integral in fractional units. For a check using the state variables, evaluate $1-(D-C)/D_0$ at the current zero using the stored energies and mass work. Its offsets from $f_{\rm stat}$ are about $1.10\times10^{-11}$ and $1.17\times10^{-11}$.

## Independent integration with creation disabled

[legacy.py](legacy.py) integrates over transverse momentum analytically. Setting $r_i^2=d_i^2+\mu^2\alpha^2$ and $X_i=\operatorname{erfcx}(r_i\sqrt{\pi/y_i})$, direct integration of the exponential density gives

$$
L_i=\langle\omega_i\rangle=r_i+\tfrac12\sqrt{y_i}\, X_i,\qquad
T_i=\langle1/\omega_i\rangle=\pi X_i/\sqrt{y_i}.
$$

Then $J=\sum_i w_i d_i T_i$, $M=\mu^2\alpha\sum_i w_iT_i$, $P_L=\sum_i w_i d_i^2 T_i$ and $P_T=\tfrac12\sum_i w_i(L_i-r_i^2 T_i)$ per transverse direction. For the single seed projection the magnetic equation integrates exactly. With primes denoting derivatives in elapsed $s$,

$$
x=x_0+\frac{3(A-A_0)}{a_*\lambda},\qquad
A'=y/\alpha,\qquad
y'=(Bu-3/a)x/\lambda-J/\alpha.
$$

We use the same interpolated incident history and shell equations as Cloud 8, reconstruct the initial gap mass from the junction and evolve $a,H,\phi,u$ and gap mass throughout. The solver integrates $I,C$ and $R=\int Buxy\,ds/\lambda$ separately. For $W=(x^2+y^2)/2$ the second balance is $\Delta W=R-I$. The stored scalar fraction is the signed transfer $-R/D_0$. The scalar force contributes an impulse $-\int Bxy\,ds/(\lambda\alpha^4)$ in units of $\epsilon$, stored as `du_over_eps`. The direct displacement of the background due to this tiny force is below binary64 resolution.

| Event | Elapsed $s$, pulse 0 | Elapsed $s$, pulse 1 | $-I/D_0$, pulse 0 | $-I/D_0$, pulse 1 |
|---|---:|---:|---:|---:|
| Half returned | 52,001.49 | 56,301.13 | 0.500000 | 0.500000 |
| Most negative physical field | 62,396.21 | 66,955.91 | 0.852726 | 0.854610 |
| Conduction current zero | 64,878.82 | 69,452.21 | 0.883430 | 0.885036 |
| Next electric zero | 72,637.88 | 77,208.79 | 0.805551 | 0.808738 |

The field reaches $E/E_0=-0.02991761$ and $-0.02986549$. When the current cancels, the stress differences $(P_L-P_T)/D$ are still 0.99993382 and 0.99993393. Oppositely directed streams cancel in a first moment and add in a second moment. At this event $-R/D_0$ is 0.724970 and 0.729387. The difference between the returned work and scalar transfer is exactly the gain in wave energy. By the next electric zero only $3.54\times10^{-13}$ and $3.56\times10^{-13}$ remain in $W$, and $-R/D_0$ matches the final returns to six decimals. This is reversible work in a local model. It supplies no temperature estimate.

## Reproduction and limitations

After `python -I -B prepare.py`, run `python -I -B legacy.py` against [legacy.json](legacy.json). Pass `--write` to regenerate it. DOP853 uses maximum steps of 600 and 120 and relative tolerances of $10^{-8}$ and $2\times10^{-11}$. Event times change by less than 0.0034 in elapsed $s$ and returns by less than $2.4\times10^{-7}$ in this refinement. At the current zero the fine integrated return differs from the static prediction by less than $2\times10^{-10}$ for each pulse.

The script checks moments against 24-point Gauss–Laguerre quadrature at the five recorded states and independently solves for the minimizing potential at the recorded current zero. At 513 equally spaced times plus the events, the fine absolute residuals of both energy balances stay below $6\times10^{-13}$ in these runs. Sampled signs and event detection support one trough and one current zero on each negative lobe. These numerical checks do not certify all intermediate times. The shared Cloud 8 initial data and the classical collisionless description remain assumptions.
