# Electric response starting from two shell crossings

**In both finite calculations, the local electric field reverses. Nearly all of the energy transferred into the charged modes by then was already present in the wave when the calculation started.** The rolling scalar supplies about 1% of the charged-mode energy at the first integer sample after reversal. For the first history we also set its coupling to zero after initialization. The field still reversed.

We start from two simulated HDblast shell states, discard the assumed current from that time onward, initialize a charged field in an instantaneous vacuum and solve for its current. There is no imposed electric pulse shape after initialization. The price is a new initial-state assumption at a nonzero field. This calculation cannot show how the earlier state arose or whether it could survive an earlier onset of the same current.

## What the shell supplies

Start from [the Cloud 5 study](https://doi.org/10.5281/zenodo.25134675) at $n=3$, $K=1000$, initial classical wave density $10^{-60}$ and passive current coefficient $\nu=320000$. Repeat the [Cloud 6 extraction](https://doi.org/10.5281/zenodo.25135595) at the first sampled upcrossing of wave density $r_*=10^{-25}$, excluding the previous reservoir. Use cubic Hermite interpolation with the earlier equations for endpoint derivatives. The [inputs](patch.json) record the crossing states and both surrounding knots of the incident amplitude $j$. Use a linear interpolation of $j$ between these knots. The reflection $(j-bu)^2$ is recomputed. It does not change the imposed incident signal in this short calculation.

Use $L=50\times10^{-6}/(1.973269804\times10^{-16})$ GeV$^{-1}$, $M_4=2.435\times10^{18}$ GeV, $q=.303$, $m=.000511$ GeV and

$$
\epsilon=2r_*,\quad E_0=\sqrt{6\epsilon}\,M_4/L,\quad
\Omega=\sqrt{qE_0},\quad \lambda=\Omega L,\quad \mu=m/\Omega,\quad
s=\lambda(t-t_*).
$$

Here $t$ is dimensionless shell proper time. Keep $0\le s\le64$. The shortest remaining part of the crossing step among all four input histories is greater than 105 in $s$. This avoids extrapolating the incident signal. The earlier solver did not resolve this interval internally. The quantum calculation integrates its own equations here.

Let $\alpha=a/a_*$, $x=X/(a_*^2\sqrt\epsilon)$ and $y=Y/(a_*^2\sqrt\epsilon)$. Rotate the two quadratures once so that $y_*$ points along $p=(1,0)$. Use the projection along $p$ as a homogeneous electric field in a local patch. The other component remains classical. This represents the initially dominant electric amplitude, without a spatial solution of the Dirac equation on the sphere. We retain magnetic energy and its effect on the wave, while neglecting magnetic deflection and spatial gradients in the particle equation. This approximation can deteriorate close to an electric zero.

| 16,384-step input | $t_*$ | $x_{1*}$ | $y_{1*}$ | Previous reservoir $Z_0$ |
|---:|---:|---:|---:|---:|
| 0 | 0.00563569227 | 0.000140920 | 0.999999990 | 7.63518 |
| 1 | 0.00563253298 | 0.000141257 | 0.999999990 | 7.65415 |

The reservoir $Z_0=Z_*/(a_*^4\epsilon)$ is carried separately as radiation. It cannot fund the new current. We change the current abruptly. The initial electric slope per unit $s$ changes from about $9.7\times10^{-6}$ to $1.60\times10^{-4}$. This is a finite restart, with no adiabatic preparation, inherited charged particles, polarization or calculation of their removal. The prehistory is a reference trajectory, not a proposed microscopic solution.

The [high-momentum analysis](tail.md) shows how an instantaneous reset can spoil convergence even in a smooth prescribed pulse. That proof uses flat spacetime and a spherical cutoff. It gives a warning for this calculation. It does not decide convergence of the coupled shell model with a cylindrical cutoff.

## Coupled local equations

A prime means $d/ds$. Write $B=5.201356182\ldots\times10^9$ for the axion coupling and $u=d\phi/dt$. The potential variable $\mathcal A$ starts at zero. The projected electric field is $E/E_0=p\cdot y/\alpha^2$. Use

$$
x'=\frac{3y}{a\lambda},\qquad
y'=\frac{Bu-3/a}{\lambda}x-\frac{pJ}{\alpha},\qquad
\mathcal A'=\frac{p\cdot y}{\alpha}.
$$

Use local comoving momenta scaled by $a_*\Omega$ with longitudinal label $k$ and transverse magnitude $l$. After the usual volume rescaling of the spinor, the three anticommuting Dirac matrices for transverse momentum, mass and longitudinal momentum reduce to two Pauli blocks of opposite orientation. In each block $\sigma=\pm1$ use

$$
h_\sigma=(l,\sigma\mu\alpha,k+\mathcal A),\qquad
\omega=|h_\sigma|,\qquad R_\sigma'=2h_\sigma\times R_\sigma/\alpha,\qquad
R_{\sigma*}=-h_{\sigma*}/\omega_* .
$$

Here $R$ is the spinor's Pauli expectation vector. Define $\int_b=C\sum_{\sigma=\pm1}\int_{-K_b}^{K_b}dk\int_0^{U_b} l\,dl$ with $C=q^2/(4\pi^2)$. The main band uses $K_b=45$ and $U_b=2$. Subtract the instantaneous filled negative-energy level within this fixed comoving band. The resulting energy, current and mass derivative are

$$
D=\int_b(\omega+h\cdot R),\qquad
J=\int_b(R_z+h_z/\omega),\qquad
M=\int_b\sigma\mu(R_y+h_y/\omega).
$$

The stored number diagnostic is $\int_b(1+h\cdot R/\omega)/2$. It is basis-dependent during the evolution. The finite subtraction and band are part of the model. Neither a high-momentum continuum limit nor charge renormalization is supplied. The vacuum choice, band edge and gauge convention matter.

Since $h\cdot R'=0$, the wave $W=(|x|^2+|y|^2)/2$ and charged modes obey

$$
D'=\mathcal A'J+\alpha'M,\qquad
W'=\frac{Bu}{\lambda}x\cdot y-\mathcal A'J,\qquad
(W+D)'=\frac{Bu}{\lambda}x\cdot y+\alpha'M .
$$

These energies are physical densities multiplied by $\alpha^4/E_0^2$. The current work is signed. Positive work on the modes is lost by the wave once. The scalar's work and the mass term from contraction are tracked separately.

## Coupling to the homogeneous background

In the shell units $6M_4^2/L^2$ define

$$
r=\epsilon(W+D+Z_0)/\alpha^4,\qquad
\mathcal T=\epsilon\alpha M/\alpha^4,\qquad
e=V+u^2/2+r,\qquad G=\epsilon B(x\cdot y)/\alpha^4.
$$

Use an isotropic mean pressure $(r-\mathcal T)/3$ for these sectors. This trace is fixed by the energy identity, which gives $\dot r+H(4r-\mathcal T)=uG$. Dots denote $t$ derivatives. With $F=j^2$, $P=(j-bu)^2$, and gap mass $m_g$,

$$
\begin{aligned}
\dot a&=aH,\qquad \dot\phi=u,\qquad
\dot u=2bj-(b^2+3H)u-V_\phi-G,\\
\dot H&=a^{-2}-2m_g/a^4-(1+e)(3u^2+4r-\mathcal T)-F-P,\\
\dot m_g&=-2a^4[(1+e+H)F-(1+e-H)P].
\end{aligned}
$$

Use $v=\phi/.0012$, $V=.01272v^2(3-2v)$ and $b=95[(10^6\phi)^2+.01]^{-.1}/[1+(10^6\phi/69)^2]$ throughout this short climb. Project the transported mass at fixed $H$ to $m_g=a^4[H^2+a^{-2}-e(2+e)]$. The largest initial projection is below $7.8\times10^{-7}$. The sector density correction to this projection is below double precision.

The solver includes the direct matter terms but their changes to $u,H,m_g$ are below floating-point resolution compared with the background. It separately integrates the direct terms divided by $\epsilon$ before addition. For example, for pulse 0 by $s=64$ the direct contribution $-\int G\,dt$ is about $-9.5\times10^{-27}$. These are integrated terms along the computed path. They do not resolve a difference of two gravitational trajectories. Spatially anisotropic stresses and return propagation to the emitters remain outside the patch model.

## A short-time bound on the source

Suppose $4.69\le a\le4.71$, $|u|\le.1$, $|H|\le.02$, $B\le5.202\times10^9$ with $B\ge0$, $\lambda>4.52\times10^8$, $|x_*|<.000142$, $K_b\le55$, $U_b\le3$ and $\mu<.287$. Initially $W+D=.5$. On any prefix through a putative first crossing of $.511$, positivity of $D$ from unit spin lengths gives $|y|<1.012$. Hence

$$
|x|\le |x_*|+64\frac{3(1.012)}{4.69\lambda}<.0001421,\qquad
|M|\le4\mu C K_b U_b^2<1.322 .
$$

The absolute integral of the scalar power is below $.01060$ and that of $\alpha'M$ below $4\times10^{-9}$, using $\alpha'=\alpha H/\lambda$. Together they exclude that first crossing. Thus **$W+D<.511$** on the interval under the hypotheses, independent of the time integrator. The inherited reservoir is separate. This bound concerns the short interval after the imposed reset.

## Results and checks

| Input | First electric zero in $s$ | $E/E_0$ at 64 | No current at 64 | $D$ at 52 | $D$ at 64 | Scalar work by 52 |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 51.76127 | −0.31629 | 1.01025 | 0.504988 | 0.454676 | 0.005007 |
| 1 | 51.76125 | −0.31629 | 1.01025 | 0.504987 | 0.454675 | 0.005006 |

These zeros occur about $1.91\times10^{-20}$ seconds after the chosen start. From $s=52$ to 64 the charged energy $D$ falls by about **9.96%** in both cases. During this interval the scalar work also decreases slightly as the field reverses. For pulse 0, $W$ rises by about .05000, $D$ falls by .05031 and net scalar work changes by $-.000311$. The extra energy is returned to the scalar. This example gives no particle count after the field has settled, collision rate or thermalization time.

The [solver](patch_core.cpp) composes symmetric drift and rotation steps with fourth-order coefficients $c,1-2c,c$ for $c=1/(2-2^{1/3})$. During each drift it uses fourth-order Runge–Kutta for the classical evolution without the Dirac current, with the radiation and charged corrections to gravity applied separately. At fixed geometry and potential it rotates each spin exactly about $h$ and integrates the parallel and transverse parts of the current analytically. These impulses update the projected electric amplitude. If the total impulse is $I$, the current work is $I(p\cdot y-I/2)$ using the incoming amplitude. The direct gravitational corrections and trace work use half steps around each rotation. The main run uses 32 steps per unit $s$ and $1152\times18$ Gauss–Legendre nodes per spin.

| Pulse 0 check | First zero | Maximum electric change at integer $s$ |
|---|---:|---:|
| 48 steps per unit | 51.76127 | $1.49\times10^{-7}$ |
| $2304\times24$ nodes | 51.76123 | $3.87\times10^{-6}$ |
| $K_b=38,\ U_b=1.5$ | 51.85574 | $2.57\times10^{-3}$ |
| $K_b=55,\ U_b=3$ with $1600\times24$ nodes | 51.69002 | $2.15\times10^{-3}$ |
| No scalar coupling after restart | 51.61779 | $3.75\times10^{-3}$ |

Zeros use linear interpolation of adjacent signed field samples. The band sensitivity is much larger than the difference between the two launch histories. Repeating the main tests with 8,192 instead of 16,384 launch steps changed the electric field at integer $s$ by less than $7\times10^{-12}$. Across the runs the maximum combined energy and charged work residuals at quarter-unit samples were below $6.6\times10^{-8}$. An independent DOP853 integration using complex two-component spinors on a $16\times6$ grid with $K_b=4,U_b=1.5$ agreed with the rotation method using 64 steps per unit within $4.2\times10^{-10}$ in field, potential, energy and current at $s=0,1,2$.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python -I -B patch.py` with NumPy, SciPy and a C++17 compiler available as `c++` or `CXX`. This builds the solver in a temporary directory and checks the [archived runs](patch.json) from the stored crossings. Pass the prepared Cloud 5 root as the only argument to repeat the four launches and crossing interpolation as well. The JSON groups the inputs by pulse and launch step count. Each run's states give the electric field, projected potential, wave and charged energies, signed work integrals and numerical residuals at integer $s$.
