# Can a different switch restore the parent energy budget?

[Study guide](README.md) · [Proof checks and trials](cost.py) · [Results](cost.csv) · [Pair spectrum](window.md) · [A finite example](moments.md)

**At the shortest observation time, every nonzero real switching profile in the class below assigns at least 25.3% more mean energy to the pair than the corresponding parent would carry at readout.** The bound permits arbitrarily weak amplitudes. It is a ratio for transitions, independent of how rarely they occur. It says nothing about a 25% change in the energy of the entire universe.

This explains a limitation of an attempted cure for the [high-frequency problem](window.md). Suppressing the youngest particles can make the total finite. Even then, choosing a smoother time profile cannot by itself make these weights describe isolated decays that conserve free energy at emission. A time-dependent interaction can exchange energy with its source. The calculation does not track that source or the renormalized stress tensor.

## 1. Scope of the inequality

Consider one parent born at $z$ and observed at $T$, where both times denote $\ln a$. Use $P=p_*e^z$, $p_*=\kappa/2$, $\kappa=\sqrt{1-4\mu^2}$, $\mu=0.01$ and $\Omega=\sqrt{P^2+a^2\mu^2}$. Momenta and energies are comoving, in field-mass units. Time $t\in[0,L]$ measures dimensionless conformal time after birth. Use the same expansion bounds as in [the infrared estimate](bounds.md), so

$$
 L\le L_m=\frac{2(e^{T/2}-1)}{gQ},\qquad
 d_0=\tfrac12-p_*\le \phi'(t)=\Omega-P\le
 d_1=\sqrt{p_*^2+\mu^2e^{2T}}-p_* .
$$

The lower limit follows from the gap at birth. The upper limit maximizes the gap at the smallest parent momentum and largest scale factor.

Assume a real amplitude $h(t)$, common to the two helicities and all directions, with zero endpoint values and square-integrable weak derivative. It may depend on the birth time and may change sign. A constant complex phase is immaterial. Take $h$ nonzero. Retain the first-order spinor kernel, massless daughters and incoherent sum over parents. Define the real two-component function $G=h(b_+,b_-)$ with $b_\pm=\sqrt{1\pm P/\Omega}$. Extend $G$ by zero outside $[0,L]$. Write

$$
 F=\widehat{G e^{i\phi}},\qquad
 \widehat f(\sigma)=\int f(t)e^{-i\sigma t}dt,\qquad
 n=\|G\|_2^2=\int_0^L 2h^2 dt .
$$

For frequency norms use measure $d\sigma/(2\pi)$. The subscript $+$ on a norm restricts to positive frequencies. On a component of a vector the sign labels helicity. The [angular reduction](window.md) gives the probability density in $\sigma=k+y-P\ge0$,

$$
 \frac{d\mathcal P}{d\sigma}
 =\frac{\eta}{4\pi}\left(\sigma |F|^2+2P|F_-|^2\right).
$$

## 2. The finite interval forces a minimum frequency spread

First, for either component $G_j$, projection onto positive frequencies gives

$$
 \|F_j\|_+^2
 =\tfrac12\|G_j\|_2^2+
 \frac1{2\pi}\int_0^L\!\int_0^L G_j(t)G_j(s)
 \frac{\sin(\phi(t)-\phi(s))}{t-s}\,ds\,dt .
$$

This follows from the [half-line Fourier identity](moments.md). The quotient is bounded by $d_1$ in magnitude. Cauchy–Schwarz and the full Parseval norm then give

$$
 \|F_j\|_+^2\le c\|G_j\|_2^2,\qquad
 c=\min(1,\tfrac12+d_1L_m/(2\pi)).
$$

Second, set $\bar d=(d_1+d_0)/2$ and $\delta=(d_1-d_0)/2$. After removing the carrier $e^{i\bar d t}$ and a constant phase, the remaining phase $\psi$ has $|\psi'|\le\delta$ and $|\psi|\le\delta L/2$ by centering its range. With $S=\|\sigma F\|_+$, restricting first to $\sigma\ge\bar d$ and using $\omega=\sigma-\bar d$ gives

$$
 S\ge \|\omega\widehat{G e^{i\psi}}\|_+
 \ge\frac{\|G'\|_2}{\sqrt2}
       -\|(G(e^{i\psi}-1))'\|_2 .
$$

The first term uses the even power spectrum of a real function and Parseval's identity. The subtracted error is at most $(\delta L/2)\|G'\|_2+\delta\sqrt n$. The zero endpoint values imply the interval Poincaré inequality $\|G'\|_2\ge\pi\sqrt n/L$. Therefore

$$
 \frac{S}{\sqrt{cn}}\ge X=
 \frac{\pi}{L_m\sqrt c}
 \left[\frac{1}{\sqrt2}-
 \left(\frac12+\frac1\pi\right)\delta L_m\right]_+ .
$$

## 3. Converting frequency spread to an energy cost

Cauchy–Schwarz and $2P\|G_-\|_2^2\le d_1n$ imply

$$
 \mathcal P\le\frac{\eta}{2}\left(S\sqrt{cn}+d_1 cn\right),\qquad
 \int_0^\infty \sigma\,d\mathcal P\ge\frac{\eta}{2}S^2 .
$$

The helicity inequality uses $P(1-P/\Omega)\le\Omega-P$. Every nonzero compactly supported profile has positive probability here, since its Fourier transform cannot vanish throughout a half-line. Dividing and using monotonicity gives

$$
 \boxed{\langle\sigma\rangle\ge s_0=\frac{X^2}{X+d_1}.}
$$

When $s_0>d_1$, the pair has mean energy at least $P+s_0$ and $\Omega_T\le e^T/2$. Hence

$$
 \frac{\langle k+y\rangle}{\Omega_T}\ge1+2e^{-T}(s_0-d_1).
$$

For $s_0\le d_1$ use only $P/\Omega_T\ge p_* /(p_*+d_1)$. Each inequality also applies to a nonnegative mixture of births with finite totals and a nonzero count, dividing total pair energy by the sum of $\Omega_T$ weighted by transition probabilities.

| $\eta$ | $T$ | Lower bound on ratio | Sine trial | 32-mode trial |
|---:|---:|---:|---:|---:|
| $10^{-10}$ | 0.31486 | 0.999624 | 0.9999762 | 0.9999714 |
| $10^{-8}$ | 0.0258997 | 1.001887 | 1.002919 | 1.002901 |
| $10^{-6}$ | 0.00253203 | 1.024730 | 1.032427 | 1.032064 |
| $10^{-4}$ | 0.000252628 | 1.253106 | 1.327602 | 1.323735 |

Lower bounds are rounded down. The width labels a different observation time in each row. At fixed time and prescribed background $\eta$ cancels from the ratio. The trial columns are separate numerical examples. The slowest row even admits an example below unity, so the excess conclusion cannot be applied indiscriminately to longer intervals.

## 4. How close can trial functions get?

For one parent born at $z=0$ with $q=20e^{-3v/2}$ take real linear combinations of $\sin(j\pi t/L)$ with $j=1,\ldots,J$. The probability and the numerator of $\langle\sigma\rangle$ are quadratic in these coefficients. Evaluate their real symmetric matrices $N,S_1$ by the [positive-frequency projection](moments.md), omitting the common $\eta/2$. Minimize the quotient by solving $S_1 u=\lambda N u$ for its smallest eigenvalue. The single sine is the $J=1$ case. For $J=4,8,16,32$ the span grows, so the minimum can only decrease. Rescaling the coefficient vector to unit sum of absolute values keeps the time profile bounded by one without changing the quotient.

The trials give achievable numerical comparisons at a particular birth. They do not prove a sharp constant. The [code](cost.py) compares 112 and 160 Gauss nodes, each paired with one additional node for the second time variable, checks positive definiteness and re-evaluates the minimizing quotient. It uses 45-decimal interval arithmetic for the analytic inequalities.

## 5. What would supply the difference?

As a bookkeeping check, consider a regulated unitary single-parent Hamiltonian with that free parent level, fixed pair energies, and a Hermitian interaction that vanishes at both endpoints. Starting from the parent, the Schrödinger energy identity gives

$$
 E_{\rm pair}-\Omega_T\mathcal P
 =\int_0^L\langle\partial_t H_{\rm int}\rangle\,dt
   -\int_0^L \dot\Omega(t)\mathcal P_{\rm pair}(t)\,dt .
$$

Indeed the free Hamiltonian derivative contributes $\dot\Omega$ times the surviving parent probability, and the final survival probability is $1-\mathcal P$. In expansion the last integral enters with a minus sign. A positive difference therefore requires positive work from explicit time dependence of the interaction in this regulated system. The adiabatic spinor factors as well as the envelope can depend on time. The first-order probabilities give a leading diagnostic, without separately evaluating or renormalizing either work integral. At intermediate times a sharp readout can be ultraviolet sensitive. No violation of energy conservation in the complete theory follows.

## Reproduction

Run **python3 -I -B cost.py** or add **--write** to rebuild [cost.csv](cost.csv). Inputs are the [earlier deadlines](../HDBLAST_PLASMA_20261215/duration.csv) and [background calibration](../HDBLAST_SEQUENCE_20261215/late.csv). The columns give $\eta,T,L_m,d_1,c,X,s_0$, the ratio floor and five trial ratios for $J=1,4,8,16,32$.
