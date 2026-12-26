# Independent calculation on a retarded time grid

[Study](README.md) · [Solver](retarded.cpp) · [Reproduce](retarded.py) · [Null coordinates](../HDBLAST_OBLIQUE_TRANSPORT_20261226/geometry.md)

A fixed grid of outgoing null times gives a separate way to track the overlapping beams. It also permits an absorption calculation that avoids differentiating the dominant part of the observed mass loss. On a common wall clock the change in the late mean brackets the prescribed 5.6824% gain for **both** reference choices.

| Input for the 800 scale | Late mean | Relative to the band without steering | Relative to a radial stream | Closing density |
|---|---:|---:|---:|---:|
| No steering | $8.384739\times10^{-7}$ | 1 | 0.998435 | $3.335212\times10^{-6}$ |
| $\delta=0.0035$ | $8.859799\times10^{-7}$ | 1.056658 | 1.055004 | $3.336051\times10^{-6}$ |
| $\delta=0.0036$ | $8.877761\times10^{-7}$ | 1.058800 | 1.057142 | $3.336080\times10^{-6}$ |

Steering increases closing density relative to the unsteered finite band. All three densities remain below the purely radial control $3.339265\times10^{-6}$. The amplitude giving the same relative gain depends on the control. These are numerical comparisons in the prescribed classical model.

## Fixed retarded times and transported labels

Set $z=1/r$, $x=1/e-z$, $F=1+z^2-\mu z^4$ and $f=F/z^2$. Write $\mathcal A=\exp\psi$ in the outgoing null metric $-f\mathcal A^2du^2-2\mathcal A\,du\,dr+r^2d\Omega_3^2$. At the source $\mathcal A=1$ and $du=ds/b(s)$. Here $s$ is source proper time and $b=\sqrt{f(s,e)}$. Each quadrature direction $i$ carries an advected **source label** $m_i=\mu_e(s_i)$. The common mass function $\mu(x,u)$ can differ from every $m_i$.

At each $s$ use $q=\sin^3\theta=q_0(s)+\Delta q(s)y_i^3$ and integrate over $0\le y\le1$ by Gauss–Legendre quadrature with weights $w_i$ incorporating $3y_i^2$. The inputs are
$$
 q_0=[2\delta h-(\delta h)^2]^{3/2},\qquad
 \Delta q=\frac{1.01J_0}{K_{\rm cap}}\left(\frac{0.10278215}{\Sigma}\right)^{5/2},
$$
with the [earlier gate and current](../HDBLAST_OBLIQUE_TRANSPORT_20261226/solution.md), and $K_{\rm cap}=800$ for the table. The quoted $\delta$ determines the inner edge. The solver also tests a zero-width radial beam and the scale 4000.

Let $\eta_i=\log(K_i/b_i)$ for Kodama energy $K_i$ with unit emitted local energy, $\ell_i=e\sin\theta_i$, $L_i=\ell_i^2/K_i^2$, $c_i=\sqrt{1-FL_i}$. Define
$$
 V_i=\frac{L_i}{c_i(1+c_i)},\quad d_i=\frac{(1-c_i)^2}{c_i},\quad
 M_i=-\frac{w_i e^{\eta_i}}{\mathcal A}\partial_u m_i .
$$
Set $M_i=0$ before its stream starts ($m_i>8$). With $D_i=\partial_x+(V_i/\mathcal A)\partial_u$ the equations are
$$
 D_i m_i=0,\qquad
 D_i\eta_i=\frac{z^4}{2F^2}\sum_j M_j(d_i-d_j),\qquad
 \partial_x\psi=\frac{z^4}{2F^2}\sum_j M_jd_j,\qquad
 \partial_x\mu=\sum_j M_j V_j.
$$
The last two derivatives hold at fixed $u$. Evolve the small mass correction $\mu-8-\sum_i w_i\min(m_i-8,0)$, whose derivative is $\sum_i M_i V_i(1-e^{-\eta_i})$. It starts at zero, as do $\psi$ and $\eta_i$. This treatment retains the leading edge without differencing a discontinuous luminosity.

## Absorber with the common mass derivative eliminated

At the wall $S=\lambda+Yz^4$, $H^2=S^2-F$, $W=S+H$ and $\lambda=9/8$. A prime now means differentiation along the wall with respect to $x$. Then
$$
 u'=\frac{1}{\mathcal A HW},\qquad t'=\frac1{Hz},\qquad
 \Gamma_i=M_i\left(\frac1{HW}-V_i\right),\qquad
 I=\frac{1}{2F}\sum_i\Gamma_i(1-c_i).
$$
Here $t$ is receiver proper age from the radial vacuum marker. Incidence requires $Sc_i>H$. By the mass and absorption equations
$$
 \mu'=-\sum_i\Gamma_i,\qquad
 Y'=\sum_i\Gamma_i\frac{S-Hc_i}{2F}=-\frac{\mu'}{2W}+HI.
$$
Consequently $B=Y+\mu/(2W)$ obeys
$$
 W'=\frac{2(\lambda^2-1)-2(W-\lambda)^2-z^2}{Hz}+z^4 W I,\qquad
 B'=HI-\frac{\mu W'}{2W^2}.
$$
The solver evolves $B$, using $P=\lambda+Bz^4$, $W=P+\sqrt{P^2-1-z^2}$, $H=(W-F/W)/2$ and $Y=B-\mu/(2W)$. It integrates a second copy of the $W$ equation to check the reconstruction. The exposure uses integration by parts,
$$
 \int z^4\,dY=\Delta(z^4 Y)+\int4z^3 Y\,dx .
$$
Cumulative received heat is $zY+\int Y\,dx$ and expansion work is $\int Y\,dx$. Independent integrals of the original $\mu'$ and $zY'$ check the mass and heat balances.

## Numerical controls

Run **python3 -IB retarded.py** with g++ supporting C++17. The solver uses a uniform $u$ grid over $[-0.02,0.49]$, fourth-order centered differences inside, and backward differences at the two upper rows. Two lower vacuum rows extend the incoming label slope. The source formula continues as an auxiliary label at negative times, where the particles have zero weight. A cubic interpolant supplies label values and derivatives at the receiver. The radial march uses fourth-order Runge–Kutta with maximum step $0.55/N_x$. It starts the wall at $z_0=0.40539201703575862$ and $t=0$. Each discrete stream turns on at its predicted first crossing of $m_i=8$ using a local linear estimate with an Euler correction. Steps shorten to hit the exposure edges. The grid represents the outgoing solution continued through the absorbing surface for interpolation, with no incoming fields. Only the portion inside and up to the first encounter contributes.

Increasing the retarded grid count, directional order and radial resolution together from $(900,4,240)$ to $(1800,8,480)$ changed each previous and late mean, closing density, cumulative heat and work by less than $10^{-6}$ fractionally for the three tabulated cases. The finest of these runs had maximum absolute residuals below $2.3\times10^{-6}$ for the mass, $3\times10^{-10}$ for $W$ and $5\times10^{-8}$ for the heat. The solver checks sampled incidence, ordering and the advection step ratio. Sharp fronts and joins limit derivative accuracy. These are convergence checks without an interval guarantee.

The executable takes the retarded grid count, angular order, radial resolution, $\delta$ and width multiplier $4000/K_{\rm cap}$ (zero for the cold control). Each row echoes the five inputs and gives three groups ending at wall ages 2.671418026706, 3.671418026706 and 4.671418026706. Each group lists incident flux integrated since the previous edge, density, cumulative heat, cumulative work and inverse radius. The first group starts at age zero. The final four entries are maximum sampled mass, $W$ and heat residuals and maximum sampled absolute $\eta_i$ at the receiver.
