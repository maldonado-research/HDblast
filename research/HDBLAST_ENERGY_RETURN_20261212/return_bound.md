# How much energy must the charges give back?

**Starting with the two recorded Cloud 8 populations, the electric field must reverse. The particles give back more than 83.7% of their initial energy through net electric work before the next field zero.** This holds even if new pair creation during the reversal is reduced by an arbitrary factor between zero and one. The pressure remains strongly directed along the field throughout. Both conclusions are conditional on the homogeneous collisionless model below.

Less than 19% of the initial particle energy can be present in the electric field at any one time. Much of the work passes through the field to the rolling scalar. The net return reaches a maximum, then decreases as the current changes direction. At the next zero the scalar has recovered more than 75.5% of the initial particle energy in both cases.

## Numerical bounds

Start the clock at the first electric zero after the positive peak. Let $D_0$ be the particle energy there and $\mathcal R$ the subsequent signed electric work returned by the particles, **including** the cost of newly created pairs. The table gives strict bounds through the next electric zero. The multiplier $f$ acts on the creation rate. The first two rows cover arbitrary suppression, including no further births. The last two cover the dilute and dephased rates in this model.

| Pulse | Allowed $f$ | Maximum $\mathcal R/D_0$ | Next zero in $\Delta s$ | $\mathcal R/D_0$ at that zero | Peak reversed $\lvert E\rvert/E_0$ |
|---:|---:|---:|---:|---:|---:|
| 0 | $[0,1]$ | (83.7%, 88.5%) | (68,000, 76,700) | (75.5%, 81.3%) | (.02829, .03010) |
| 1 | $[0,1]$ | (83.9%, 88.6%) | (72,600, 81,700) | (76.0%, 81.7%) | (.02824, .03010) |
| 0 | $[.999,1]$ | (84.3%, 85.1%) | (70,100, 72,900) | (76.4%, 78.8%) | (.02840, .02891) |
| 1 | $[.999,1]$ | (84.5%, 85.3%) | (74,400, 77,900) | (76.8%, 79.3%) | (.02835, .02891) |

Throughout the entire negative pulse, including both endpoints, the pressure along the field minus either transverse pressure satisfies
$$
P_L-P_T>0.99984\,D .
$$
With $f\ge.999$ the factor increases to $0.99989$. Here $D$ is the particle energy **at that time**. These are bounds on the local mean stress. They allow angular averaging over many differently oriented patches to give a different large-scale stress.

The particles have already returned half their initial energy before $\Delta s=52600$ in pulse 0 and $57000$ in pulse 1. The latter is less than $2.11\times10^{-17}$ seconds at the chosen scale. A process meant to prevent that much return must change the evolution by then. This comparison does not supply a collision frequency or prove whether the particles scatter.

## What is assumed

Use the [Cloud 8 shell equations and energy units](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/model.md) with the original prescribed incident history and a single responding projection. The [checker](return_bound.py) reads the binary64 numbers in `zero0.json`, `zero1.json`, `birth0.npy`, `birth1.npy` and the preceding study's `base/input.json` as exact inputs. Set the initial electric amplitude exactly to zero. Take the initial mass coordinate in $[9,10]$, which includes the junction value in both cases. There is no perpendicular wave, preassigned reserve, collision, particle escape, magnetic deflection or coherent quantum interference in the equations used here.

Time $s=\lambda(t-t_{\rm zero})$ now starts at the recorded zero. Shell time $t$ is proper time divided by $L$, $\lambda=L\Omega_0$, $\alpha=a/a_0$ and $a_0$ retains its contact value. The particle mass parameter is $\mu=m/\Omega_0$. Energies and pressures are densities multiplied by $\alpha^4/E_0^2$. We use the recorded $a,H,\phi,u,x,A$ and constants at the zero, then compute $D_0$ from the supplied population. The proof concerns a continuous evolution from these inputs. It does not certify the pre-zero integration, the interpolation of its zero or a numerical method for the continuation.

In each old row $(A_b,y_b,n_b)$, $n_b$ counts **both** members of the pairs. The positive longitudinal momentum for the current convention at the start is $b=A_{\rm zero}-A_b$. The squared transverse momentum is $\ell^2=y_b z/\pi$. Use the six-point Gauss–Laguerre distribution of $z$ with its exact positive weights. Only the zeroth and first moments, both one, enter the proof. The same argument works with the measure $e^{-z}dz$ or another nonnegative distribution with these two moments in each row. The transverse angle is uniform.

Allow continuous creation on the negative pulse by the same local formula with the field magnitude. A factor $0\le f\le1$ may depend on time, birth momentum and transverse label. The proof covers any absolutely continuous solution with an integrable creation law satisfying the stated bounds, including piecewise continuous factors, with no impulsive injections or removals. For the dephased prescription, the incident occupation exponent uses an interpolated $y_b<.032$. With $\mu>.28611$ and even allowing an extra radius factor down to $.99997$ in the mass, the correction obeys
$$
1-2P_1\ \ge\ 1-2\exp[-\pi(.28611\cdot.99997)^2/.032]>.999 .
$$
Outside the incoming momentum range the multiplier is one. The two stronger rows require this lower bound pointwise during the return. A time-stepping algorithm that discards tiny additions is a numerical approximation to the continuous law.

## Use the reversed momentum as a clock

Put $p=A_{\rm zero}-A$, $w=-y$, $d\eta=ds/\alpha$. Until the next zero,
$$
\frac{dp}{d\eta}=w,\qquad x=x_0-cp,\qquad c=\frac3{a_0\lambda},
\qquad g=\frac{\alpha}{\lambda}(Bu-3/a).
$$
Here $x_0$ is the magnetic amplitude at the electric zero. An old cohort has signed momentum $b-p$ and energy per particle $\omega=\sqrt{(b-p)^2+\tau^2}$ with $\tau^2=\mu^2\alpha^2+\ell^2$. A new cohort born at $r\le p$ has signed momentum $r-p$. Write $J_o$ for the signed old conduction current, $J_n\ge0$ for the magnitude of the new conduction current, and $J_b\ge0$ for the birth energy per unit $p$. All velocities are signed momenta divided by $\omega$. With $J=J_o-J_n-J_b$ and $K=w^2/2$,
$$
\frac{dw}{d\eta}=J-gx,\qquad
\frac{dK}{dp}=J-gx,\qquad
\mathcal R(p)=\int_0^p J\,dr=K(p)+\int_0^p gx\,dr .
$$
The differential equations hold almost everywhere. The first also has one-sided limits at the endpoints because the birth current tends uniformly to zero as $w\to0$ and the conduction current is continuous. The bounds at $p=0$ give $dw/d\eta>10^{-7}$, so the field enters the negative branch. The second equation is used only on the open branch and by continuity at its ends.

The energy and scalar ledgers are
$$
D=D_0-\mathcal R+\int M\,d\alpha,\qquad
M=\int \frac{\mu^2\alpha}{\omega}\,dn,\qquad
\mathcal S=\int_0^p(g+c)x\,dr
=\mathcal R-K+\frac{x_0^2-x^2}{2}.
$$
Here $dn$ includes both charges. $\mathcal S$ is work returned to the scalar. At the second zero $K=0$ and $0<(\mathcal S-\mathcal R)/D_0<10^{-9}$ from the small residual magnetic energy change. This gives the scalar lower bound at the beginning of this note.

## A closed bound for the drive and geometry

Consider at most $105000$ units of $s$ and $0\le p\le900$, stopping at any earlier electric zero. On this range $1.410\times10^{-9}<c<1.411\times10^{-9}$ and $0<x<2\times10^{-6}$. We check a region with $D<1$, $w<.05$, $-.02<H<0$, $8<m_g<11$, $.152<u<.156$ and $.000193<\phi<.000230$. A first exit is impossible for the following reasons.

* The incident interpolation on this time range satisfies $0<j<.65$ in each case. The receiver coefficient is between zero and $3.76$, so the reflected amplitude also has magnitude below $.65$. The potential slope is in $(8.5,9.86)$. Energy and trace in the shell equations from wave and matter are each below $10^{-24}$. The projected backreaction on $u$ is smaller than $10^{-20}$. The scalar inequality uses $2b_sj-b_s^2u\le j^2/u$ with port coefficient $b_s$. Thus $-12.1<du/dt<-5$ and the initial values imply $.152<u<.15511$ throughout. Integrating $d\phi/dt=u$ also keeps $\phi$ in the stated range.
* The bound on $H$ gives $.99997<\alpha<1$ and $4.69<a<4.71$. In the mass and $H$ equations use $e<.03$, $u<.156$, both fluxes bounded by $.65^2$ and the preceding energy and trace bounds. Multiplying the absolute derivative ceilings by $105000/\lambda$ gives $|\Delta m_g|<1$ and $|\Delta H|<.006$. The initial values have $-.014<H<-.013$.
* Total wave plus particle energy starts below $.003$ and is nonincreasing. Its derivative is $Bu\,xy/\lambda+\alpha'M\le0$. The particle ledger also gives $D=D_0-K-\int gx\,dp+\int M\,d\alpha\le D_0$. This keeps $D<1$. The field enclosure below checks $w<.05$ up to the first zero, including within every tested momentum interval.

This proves $1.7469<g<1.7828$ while the bounds are needed. The calculation first uses that full range. Once elapsed times are bounded, the next pass also uses $u_0-12.1s/\lambda\le u(s)\le u_0-5s/\lambda$ with the previous time bounds on each interval. The check uses only these rate inequalities and the prescribed incident knots. No simulated return trajectory enters.

## Old particles, new particles and pressure

Divide $p$ and the incoming values $b$ into intervals of width $h=1/2$. For old particles $\langle\tau^2\rangle\le.28612^2+.032/\pi<.093$ at every radius. In a momentum interval and an old cohort bin separated by distance at least $d>0$, the speed averaged over the transverse labels lies in
$$
\left[\max(0,1-.093/(2d^2)),1\right].
$$
This follows from $(1+z)^{-1/2}\ge1-z/2$. Use the sign of $b-p$ for each bin. Adjacent bins have $d=0$ and speed between zero and one. In the same bin allow either sign. Summing bounds with the old weights gives $J_o^-\le J_o\le J_o^+$. The initial energy is enclosed row by row between $n_b b$ and $n_b(b+.093/(2b))$.

For new particles created at $p$, the source before the multiplier, per unit $p$ and summed over both charges, is
$$
S(w,\alpha)=\frac{.303^2}{2\pi^3}w\exp(-\pi\mu^2\alpha^2/w),\qquad
\ell^2=wz/\pi,\qquad S(0,\alpha)=0 .
$$
This follows by dividing the source per unit $\eta$ by $w$. It increases with $w$. The bare transverse measure has the same first two moments as above. For an upper bound discard the suppression and use the maximum $w$ allowed on each interval. The checker verifies $\langle\tau^2\rangle<.1$ under this unsuppressed measure, so $\langle\tau\rangle<.317$ by concavity. The new conduction magnitude cannot exceed all new weights to date. The new birth current cannot exceed $.317 S^+$ where $S^+$ is the interval source ceiling. Both contributions act against the old current.

When $f\ge.999$, a previous pass also bounds the minimum $w$ on each completed interval where the lower energy envelope is positive. Use $.999 S$ at this lower $w$ and $\alpha=1$ for a source floor. On the current interval it gives a birth-current floor with coefficient $.286<\mu\alpha$. For new cohorts born in **earlier completed** intervals, use the speed inequality with $.1$ replacing $.093$ and the minimum separation from their birth interval. The lower bounds use nonnegative integrands before multiplying by the source floor. Thus a transverse-dependent suppression is allowed without assuming its normalized distribution has unchanged moments.

The pressures obey $P_L=\int b_{\rm kin}^2/\omega\,dn$ and $P_T=\int\ell^2/(2\omega)\,dn$, where $b_{\rm kin}$ is the signed momentum at observation. Hence
$$
0\le D-(P_L-P_T)\le\tfrac32\int \tau^2/\omega\,dn .
$$
A cohort's contribution to the last integral per unit weight is at most $\min(.31,.093/d)$ for old particles and $\min(.317,.1/d)$ for new particles with the full source ceiling. At $d=0$ take the first entry. This uses $\omega\ge\tau$ and $\omega\ge d$. The checker adds the contributions at every interval, including the entire possible supply of new particles in that interval. The total weight stays below $6\times10^{-6}$. Thus $|\int M\,d\alpha|<2\times10^{-10}$. For a denominator use the initial energy floor minus the largest upper work envelope on the interval and this mass allowance.

## Crossing, duration and work enclosures

Start both envelopes for $K$ and $\mathcal R$ at zero. For each momentum interval, $x$ decreases and $g>0$. Use the current ceiling and the lower pump bound to integrate an affine upper bound for $K$. This initially requires only the old current ceiling, since the new currents have a known sign. Its largest value on the interval bounds $w$ and therefore the source. The full current lower bound now gives the affine lower bound for $K$. Integrate both current bounds directly for $\mathcal R$. Each pass is an enclosure by induction over traversed intervals. Further passes use only bounds established by previous passes. There are two passes for the common result and two further passes with the stronger source floor.

For an affine positive energy bound on a complete interval with endpoint speeds $w_L,w_R$, the corresponding integral of $dp/\sqrt{2K}$ is exactly $2h/(w_L+w_R)$. This also works from rest when the other endpoint is positive. Use the upper energy envelope for a lower time and vice versa, with $ds=\alpha\,dp/w$. For a partial interval the time upper bound for the entire interval still suffices if the lower envelope remains positive. If the lower envelope loses positivity, subsequent time upper bounds from this integration are discarded. A negative upper envelope at an interval end proves that end unreachable. Its earlier partial interval is still included in the field, stress and work estimates. In particular the speed ceiling there uses the larger of the incoming energy ceiling and zero. All traversals in this reasoning are conditional on the solution actually reaching the interval. An upper time bound for such an interval uses the full integral of the lower envelope even if the solution is only partway across. The first-exit argument then uses the positive lower envelope and finite time bound to force traversal wherever these hold strictly before the time limit.

The following momentum values are reached before the next zero. At each displayed $p$ the lower endpoint of the corresponding maximum-return bracket in the first table has already been exceeded. The time bounds apply to reaching the indicated $p$. The maximum return can occur later.

| Pulse | Allowed $f$ | $p$ | Elapsed $s$ to this $p$ | $p$ at next zero |
|---:|---:|---:|---:|---:|
| 0 | $[0,1]$ | 632 | (63,100, 64,320) | (730, 794) |
| 1 | $[0,1]$ | 642 | (67,450, 69,060) | (740, 804) |
| 0 | $[.999,1]$ | 641 | (63,600, 64,570) | (744, 756) |
| 1 | $[.999,1]$ | 651 | (67,980, 69,270) | (753, 766) |

In every row the total signed current is positive up to the indicated $p$ and negative from $p=690$ to the next zero. This accounts for the decline in net work. There could be several changes of sign in between. The half-return check uses $p=336$ and $341$ respectively. For the conversion to seconds take $L=50\times10^{-6}/(1.973269804\times10^{-16})$ in inverse GeV and $\hbar=6.582119569\times10^{-25}$ GeV seconds, giving elapsed time $s L\hbar/\lambda$.

The lower energy envelope stays positive from departure through $p=720$, reached before the time limit. For every remaining possible interval the bounds yield constants $0<a\le b$ such that $-b\le dw/d\eta\le-a$. With $w^\pm$ enclosing the speed at $720$, the additional time in $s$ lies between $.99997 w^-/b$ and $w^+/a$. This forces the next zero with nonzero slope before the time limit. The lower envelope remains positive up to the lower momentum endpoint in the last column and the upper envelope rules out reaching the upper endpoint. At the next zero use $\mathcal R=\int_0^p gx\,dr$ and the global bounds on $g$ and $c$ to enclose the final returned fraction.

## Reproduction

Run `python -I -B return_bound.py` with NumPy and the prepared Cloud 8 data. The checker uses rational inequalities and integer bounds rounded outwards. Cohort weights, current and source use spacing $10^{-20}$, energy uses $h\times10^{-20}$, speed uses $10^{-12}$ and time uses $10^{-6}$. For $x\ge0$ and $n=2^{36}$, it encloses $e^{-x}$ between $\max(0,1-x/n)^n$ and $(1+x/n)^{-n}$ by repeated squaring at spacing $10^{-40}$. The proof checks the continuous kinetic equations with the stated initial data and assumptions, independently of the time-stepping solver.
