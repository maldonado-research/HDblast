# How well does a local source predict the outgoing pair count?

**For a broad class of smooth Sauter pulses, the discrepancy is below 0.68% per crossing after integrating over transverse momentum.** This bound holds for one passage through zero longitudinal kinetic momentum, with dimensionless pulse width $T\ge1000$, crossing field $.01\le e\le .1$ and local slope $|e'|\le5\times10^{-6}$. It compares the exact final pair count assigned to that passage with the locally constant field approximation (LCFA). The bound improves to 0.081% for $e\ge.02$ within this range.

The width condition matters. At $e=.01$ and $|e'|=5\times10^{-6}$ a narrow pulse with $T=20$ gives **1,925 times** the local estimate. Both counts are small. The field and its first derivative at a single instant do not determine the production probability.

This check uses prescribed homogeneous fields in flat spacetime and the incoming vacuum of one Dirac species. It does not evolve a shell. Assigning the asymptotic count to a crossing cannot determine when the current flows or how much energy is returned to the field. All pulses here have one sign. A field reversal can send a mode through a second crossing, where occupations and phases from its first passage matter.

## Observable and exact comparison

Use $q=.303$, $\Omega^2=q E_0$, $s=\Omega t$, $\mu=m/\Omega=.28611891$ and $E/E_0=\beta\,\mathrm{sech}^2(s/T)$ with $\beta>0$. Both the longitudinal canonical momentum $k$ and transverse magnitude $\ell$ are in units of $\Omega$. For each spin,

$$
i\partial_s\psi=[(k+A\tanh(s/T))\sigma_z+\sqrt z\,\sigma_x]\psi,\qquad
A=\beta T,\qquad z=\mu^2+\ell^2 .
$$

When $|k|<A$, the longitudinal kinetic momentum increases monotonically through zero. Set $x=|k|/A$. The field and slope magnitude at that passage are $e=\beta(1-x^2)$ and $d=2xe/T$. Opposite signs of $k$ interchange the rising and falling sides and give identical final probabilities.

Define $r_\pm=A(1\pm x)$, $w_\pm=\sqrt{r_\pm^2+z}$ and $D_\pm=T[A\pm(w_+-w_-)/2]$. The exact in-vacuum to out-particle probability per spin and its local approximation are

$$
P=\frac{\sinh(\pi D_+)\sinh(\pi D_-)}
        {\sinh(\pi T w_+)\sinh(\pi T w_-)},
\qquad P_L=\exp(-\pi z/e).
$$

The finite-pulse spectrum is standard. See [Taya, Fujii and Itakura](https://arxiv.org/abs/1405.6182), [Aleksandrov, Plunien and Shabaev](https://arxiv.org/abs/1811.01419) and the spinor derivation in [Cloud 6](https://doi.org/10.5281/zenodo.25135595). The local expression gives the mean number of pairs in the mode. A vacuum persistence exponent would be a different observable.

Each interval of crossing times $ds$ labels $|dk|=e\,ds$. With two spins and each pair counted once, the number per unit physical volume per unit time divided by $\Omega^4$, assigned by crossing, is

$$
F=\frac{e}{2\pi^2}\int_0^\infty \ell\,d\ell\,P
  =\frac{e}{4\pi^2}\int_{\mu^2}^\infty P\,dz,\qquad
F_L=\frac{e^2}{4\pi^3}\exp(-\pi\mu^2/e).
$$

For a number density normalized by $q^2/\Omega^3$, its corresponding source per $s$ is $q^2 F$. Neither normalization supplies a current or a pressure.

## Error bound for all transverse momenta together

Write
$$
H=\pi T(w_++w_--2A),\quad H_L=\pi z/e,\quad
P=e^{-H}S,\qquad S=\prod_{\pm}
\frac{1-\exp(-2\pi D_\pm)}{1-\exp(-2\pi D_\pm-H)}.
$$
Indeed $Tw_\pm=D_\pm+H/(2\pi)$. Since $|w_+-w_-|\le2|k|$, both $D_\pm\ge eT^2/(1+x)$. Thus $S_*\le S\le1$ where
$S_*=[1-\exp(-2\pi eT^2/(1+x))]^2$.

Using $r_\pm=eT/(1\mp x)$ and rationalizing the roots gives

$$
0\le H_L-H=\frac{\pi T z^2}{2}\sum_\pm
\frac{1}{r_\pm(w_\pm+r_\pm)^2}\le Bz^2,
\quad B=\frac{\pi R}{4e^3},\qquad
R=\frac{1+3x^2}{T^2}=\frac1{T^2}+\frac{3d^2}{4e^2}.
$$

This proves $S_*\le P/P_L\le\exp(Bz^2)$ for a fixed mode. The upper bound grows too quickly with $\ell$ to integrate directly.

Instead, put $g=(w_++w_-)/2=A+H/(2\pi T)$. Solving for $z$ gives $z=(g^2-A^2)(1-k^2/g^2)$. With $h=H/(2\pi TA)$,

$$
J(H)=\frac{\pi}{e}\frac{dz}{dH}
=\frac{1+h-x^2/(1+h)^3}{1-x^2}.
$$

$J(0)=1$, $J'(0)=\gamma=R/(2\pi e)$ and $J$ is increasing and concave. Set $H_0=H(\mu^2)$ and $\Delta_0=\pi\mu^2/e-H_0$. Changing variables in the integral gives

$$
\frac{F}{F_L} = \exp(\Delta_0)\int_0^\infty
\exp(-u) S(H_0+u)J(H_0+u)\,du .
$$

The inequalities $1\le J(H)\le 1+\gamma H$ now yield

$$
S_*\ \le\ \frac{F}{F_L}\ \le\
\exp(B\mu^4)\,[1+\gamma(1+\pi\mu^2/e)] .
$$

The lower bound exceeds $1-2\exp(-10000\pi)$ throughout the stated range. The upper bound increases as $e,T$ decrease and $d$ increases. At $(e,T,d)=(.01,1000,5\times10^{-6})$ it is below **1.006779**. Replacing $.01$ by $.02$ or $.03$ gives **1.000805** or **1.000251**, respectively. The script verifies these rounded inequalities with rational arithmetic using $3.14159265<\pi<355/113$ and $\exp(y)\le 1+y+y^2/[2(1-y/3)]$ for $0\le y<3$.

For a tighter check on each numerical integral use $J_0,J'_0,J''_0$ evaluated at $H_0$. Since $J''$ is nonpositive and increasing, integrating the first and second Taylor bounds gives
$$
S_* \exp(\Delta_0)(J_0+J'_0+J''_0)
\le F/F_L\le \exp(\Delta_0)(J_0+J'_0).
$$

## What happens near a vanishing field?

The relative error can grow even as the absolute production becomes negligible. On one pulse with $\beta=.1$ and $T=4000$, the flux ratio rises from 1.00132 at $e=.01$ to 3.68022 at $e=.001$. At the second point $F$ is only $6.01\times10^{-120}$. This is a pulse tail. The electric field approaches zero without changing sign.

There is also an absolute bound with no slope restriction for this pulse family. In
$H=\pi Tz\sum_\pm (w_\pm+r_\pm)^{-1}$, use $1\pm x\le2$ in the square roots after factoring out $r_\pm$. This gives

$$
H\ge H_*(z)=\frac{2\pi z}{e+\sqrt{e^2+4z/T^2}},\quad
z=\frac{eH_*}{\pi}+\frac{H_*^2}{\pi^2 T^2}.
$$

As $e$ decreases or $T$ increases, $H_*$ increases pointwise. Integrating $\exp(-H_*)$ with $h_*=H_*(\mu^2)$ gives

$$
F\le \frac{e}{4\pi^2} \exp(-h_*)\left[\frac e\pi+
\frac{2(h_*+1)}{\pi^2 T^2}\right]
<5.585\times10^{-18}\quad (0<e\le.01,\ T\ge1000).
$$

The script checks the last inequality at $.01,1000$ by bounding the square root above and $\exp(h_*)$ below by 81 Taylor terms at a lower argument. This bounds the differential count per crossing time, without bounding the duration of a low-field epoch.

Modes with $|k|\ge A$ have no finite crossing. The exact spectrum still gives $P\le e^{-H}$ with $w_\pm=\sqrt{(|k|\pm A)^2+z}$. There $H\ge\pi T(\sqrt z+|k|-A)$. Integrating over both exterior regions bounds their combined **total** pair density divided by $\Omega^3$ by
$\exp(-b\mu)(\mu+1/b)/(\pi^2 b^2)$ with $b=\pi T$. This is below $10^{-398}$ for $T\ge1000$.

## Numerical checks

The [archive](benchmark.json) contains 65 broad-pulse cases, four narrower pulses at matched field and slope, five points on a fixed pulse tail and four independent spinor integrations. The broad cases use six fields from .01 to .1. At each field, match slopes $10^{-7},10^{-6},5\times10^{-6}$ by varying $T=2ex/d$ at $x=1/4,1/\sqrt3,.9$. Include the center and the maximal test slope at $T=1000$. At $x=1/\sqrt3$ the local slope is also the maximum over the pulse. In general the slope condition applies at the crossing only.

Selected ratios at $T=1000$, $d=5\times10^{-6}$ follow. Larger transverse momenta have larger relative errors here and contribute less to the integrated count.

| $e$ | $P/P_L$ at $\ell=0$ | $\ell=.1$ | $\ell=.2$ | $\ell=.4$ | $F/F_L$ |
|---:|---:|---:|---:|---:|---:|
| .01 | 1.0062664 | 1.0078967 | 1.0139353 | 1.0559785 | 1.0067744 |
| .02 | 1.0006889 | 1.0008676 | 1.0015272 | 1.0060283 | 1.0008045 |
| .03 | 1.0001990 | 1.0002506 | 1.0004411 | 1.0017386 | 1.0002509 |
| .10 | 1.0000053 | 1.0000066 | 1.0000117 | 1.0000460 | 1.0000110 |

At $e=.01$, $d=5\times10^{-6}$ the flux ratios at $T=500,250,100,20$ are 1.02406, 1.09579, 1.72919 and 1925.26. For $T=20$ the flux is $1.0511\times10^{-14}$ compared with $F_L=5.4595\times10^{-18}$. These narrow pulses have larger curvature near the crest and can vary much faster away from it.

[The script](benchmark.py) computes the spectrum with rationalized differences and decaying exponentials. It integrates $P/P_L$ against $\exp(-t)\,dt$ with $t=\pi\ell^2/e$ independently of the inverse Jacobian. Across these cases 32 and 64 Gauss–Laguerre nodes agree to within $5\times10^{-14}$ relatively in the archived run. The analytic two-sided bounds above check the result with a floating-point allowance of $2\times10^{-12}$. The numerical values are ordinary double precision.

For a separate check, propagate the negative eigenstate at incoming momentum $k-A$ and project onto the outgoing positive eigenstate at $k+A$. A fourth-order commutator-free step evaluates the Hamiltonian at the two Gauss nodes $1/2\pm\sqrt3/6$. Apply two half-step exponentials in sequence with longitudinal momenta $(p_1+p_2)/2\mp(p_2-p_1)/\sqrt3$, taking the minus sign first. The transverse term stays fixed. Matrix products use the two complex entries of the first row of each unitary matrix. No scattering formula enters the propagation.

The time window is $|s|\le20T$. Integrating the norm of the difference from the constant asymptotic Hamiltonians bounds the change in transition amplitude from omitting both tails by $2\beta T^2\log(1+\exp(-40))$, up to irrelevant phases. This is below $1.7\times10^{-7}$ of the exact amplitude for all four modes. It does not bound time discretization error.

| $e$ | $T$ | $k$ | $\ell$ | Exact $P$ | Two finest step counts | Larger relative error of the two |
|---:|---:|---:|---:|---:|---:|---:|
| .01 | 1000 | 2.66667 | 0 | $6.81362\times10^{-12}$ | $2^{18},2^{19}$ | $1.13\times10^{-9}$ |
| .01 | 1000 | −2.66667 | .1 | $2.94920\times10^{-13}$ | $2^{18},2^{19}$ | $9.22\times10^{-9}$ |
| .10 | 1000 | 2.50156 | 0 | .07639568 | $2^{21},2^{22}$ | $5.32\times10^{-11}$ |
| .01 | 20 | .00100003 | 0 | $7.30219\times10^{-9}$ | $2^{12},2^{14}$ | $2.61\times10^{-9}$ |

A coarse control with $2^{17}$ steps in the first row gave $3.21\times10^{-9}$ despite squared norm drift below $3\times10^{-12}$. Conserving norm alone cannot validate a tiny transition probability.

Run `python -I -B benchmark.py` with NumPy installed to repeat all checks and compare with the archive. No shell input files are used. The comparison leaves open the role of backreaction, multiple passages, pre-existing matter, coherence, spatial gradients, magnetic fields and expansion.
