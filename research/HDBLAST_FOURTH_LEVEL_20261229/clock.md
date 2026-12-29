# Can a funded interaction erase the radial signal?

[Study](README.md) · [Bounds](clock.csv) · [Calculation](clock.py) · [Original clock](../HDBLAST_UNMEASURED_20261229/clock.md) · [Initial populations](../HDBLAST_BLOCKS_20261229/weights.csv)

**The comparison survives opening several empty frequency levels.** For area 0.005, all three durations and every delay in the time window, the four-level model keeps level 2 more than 0.03174 in trace distance from any ensemble uniform within each of its particle counts. This includes mixtures of free thermal states. It also includes conditioning them on even level-two counts. At six levels the lower estimate is still above 0.00796. These are finite-mode calculations conditional on the launch data. The control without an incident pulse also retains a signal.

## Model and scope

Keep the [unmeasured release](../HDBLAST_UNMEASURED_20261229/smooth.md) with the pump disconnected. Add complete levels 4 through $M$ in their free vacuum. In conformal time use $H=H_0+\kappa W_M$, where $H_0$ counts free energy above vacuum and $W_M=\int{:}\phi_M^4{:}\,d\mu$ with free-vacuum normal ordering and normalized angular measure on the unit three-sphere. After free delay $d$, apply

$$
 \kappa=\theta g(u)/T,\qquad u=(\eta-d)/T,\qquad
 g(u)=140u^3(1-u)^3,\quad 0\le u\le1,
$$

and set it to zero outside. Take $T=0.15,0.20,0.30$ and $\theta=0.005,0.015,0.030$. Assume unitary evolution, the energy identity, continuity of the mean vertex at onset and differentiability on the free comparison states, including finite indicated moments. There is no occupation cutoff during the switch. The model omits a bath, odd vertices, measurement before switching and any return of the pump. We give no continuum limit or microscopic source.

The delay estimates cover $0\le d\le0.36-T$. The time left after release is strictly less than 0.36 on the inherited expanding branch with nonnegative wall density above tension and nonnegative interior mass. This larger interval is used for conservative bounds. In the specific radiation-wall continuation below, $d+T<0.35045$ suffices for completion.

## Distance from the free state

Let $\psi$ purify the released field with its idle spectator and write $\psi_f(\eta)=e^{-iH_0\eta}\psi$. Compare with the exact propagator $U(\eta)$ since release. The ray of $U^\dagger\psi_f$ starts at $\psi$. Its derivative before removing the parallel component is $i\kappa U^\dagger W_M\psi_f$. The perpendicular speed is therefore $\kappa\sqrt{v(\eta)}$, where $v=\langle W_M^2\rangle_f-\langle W_M\rangle_f^2$. The absolute overlap of two unit vectors defines their angle by its arccosine. Its rate of change is at most the perpendicular speed, by projecting the initial vector perpendicular to the current one and applying Cauchy–Schwarz. Hence the final angle from free evolution obeys

$$
 \arccos|\langle U\psi,\psi_f\rangle|
 \le \theta\int_0^1 g(u)\sqrt{v(d+Tu)}\,du
 \le \delta=\theta\sqrt{\int_0^1 g(u)v(d+Tu)\,du}.
$$

The right side uses the free state only. The comparison holds at finite area even when a series in $\theta$ would fail. An event impossible in the free state has probability at most $\sin^2(\min\{\pi/2,\delta\})$ after the switch. This applies to **odd counts at level 2**. At three levels spatial inversion forbids those counts exactly. At higher cutoffs another even-frequency level can carry the compensating parity.

## A measurement on four oscillators

Let $P$ project onto all nonvacuum radial singlets at level 2. At each even count $t>0$ there is one such ray, proportional to $(\sum_i b_i^{\dagger 2})^{t/2}|0\rangle$, since an invariant polynomial of one vector depends only on its squared length. Let $X$ project onto the nonradial complement, leaving only the vacuum outside $P+X$. The degeneracy $\binom{t+3}{3}$ is at least ten for $t\ge2$. For any state uniform within each level-two count, $\langle X\rangle\ge9\langle P\rangle$. Thus the effect $(I+9P-X)/10$ gives

$$
 D_{\rm tr}\ \ge\ (9\langle P\rangle-\langle X\rangle)/10 .
$$

This comparison needs no common temperature across counts. Restricting the comparator to global rotation singlets can invalidate uniformity of its marginal. An isotropic state alone need not be uniform. Access to all four harmonics is assumed.

To keep a conservative input population $q$, let $R$ be $P$ restricted to total free particle number at most 60, with identity on the spectator. The [recorded weights](../HDBLAST_BLOCKS_20261229/weights.csv) summed for $t_2>0$ in this range give $\langle R\rangle_f=q$ because each initial level is radial. All launches give $0<q<1/2$. The free state has zero weight in $X$. Define $x,y$ as the final norms projected onto $R$ and $I-R-X$. These auxiliary projections are used only in the proof. The actual measurement uses $P,X$ on level 2 alone.

For $\delta<\varphi=\arcsin\sqrt q$, the overlap inequality and orthogonality require

$$
 \cos\delta\le\sqrt q\,x+\sqrt{1-q}\,y,\qquad
 x^2+y^2\le1,\qquad x\ge\sin(\varphi-\delta).
$$

The last inequality follows by setting $x=\sin\alpha$ and $y\le\cos\alpha$. Since $P\ge R$ and the final probability of $X$ is $1-x^2-y^2$, the distance bound is at least $x^2+(y^2-1)/10$. Substitute $y\ge(\cos\delta-\sqrt q\,x)/\sqrt{1-q}>0$, then minimize this quadratic over the displayed lower half-line for $x$. Evaluate at

$$
 x_*=\max\left\{\sin(\varphi-\delta),\frac{\sqrt q\cos\delta}{10-9q}\right\}.
$$

Use zero whenever the lower estimate is negative or $\delta\ge\varphi$. For a uniform delay bound, any larger upper bound on the angle works in the same proof.

| Levels | Maximum odd probability, immediate | Minimum distance, immediate | Minimum distance, all delays |
|---:|---:|---:|---:|
| 4 | 0.03409 | 0.19355 | 0.03174 |
| 5 | 0.05142 | 0.16088 | 0.01909 |
| 6 | 0.08026 | 0.12022 | 0.00796 |
| 7 | 0.12658 | 0.07558 | 0 |
| 8 | 0.19680 | 0.03387 | 0 |

These upper and lower bounds take the worst case over all three durations and twelve launches at area 0.005, rounding outwards. Delays can substantially weaken the odd-count test. For example, the four-level offset case on the full grid at $T=0.15$ gives an upper estimate below 0.00576 immediately but only below 0.298 over the delay interval. At area 0.030 the immediate four-level distance estimate still exceeds 0.04774 for all launches at $T=0.15$, while some longer pulses return zero. A zero lower bound leaves the comparison undecided.

## Clock draw

Use the same [auxiliary radiation wall](../HDBLAST_UNMEASURED_20261229/clock.md) from radius 4 with fixed equal interior masses, zero bulk flux, zero additional normal matter stress, no escaping matter, tension $9/8$, $\rho=10^{-4}B/R_{\rm wall}^4$ and pressure above tension $\rho/3$. The total budget $B$ backreacts on the expansion. With $p_c>0$ the classical clock advances at unit speed and $B=|p_c|+K_{\rm pump}+E$ with field expectation $E=\langle H\rangle$. This model replaces the earlier bulk waves and charges work to the clock in expectation. It provides no guarantee on individual work fluctuations.

The point variance is $z=M(M+1)/4$, so $W_M=\int(\phi_M^2-3z)^2\,d\mu-6z^2\ge-6z^2$. The fall of the switch can add at most $6z^2\kappa_{\max}$. For the rise, write $E_0=\langle H_0\rangle_f$, $L=\|H_0\psi_f\|$, $U_b\ge\sup\|W_M\psi_f\|$ during the rise and $w\ge\langle W_M\rangle_f$ at onset. Duhamel comparison with free evolution gives $E_0-\langle H_0\rangle\le\min(E_0,2LU_b\int\kappa)$. Integrating $[(E-E_0)/\kappa]'=\kappa'(E_0-\langle H_0\rangle)/\kappa^2$ on the rise as in the previous proof yields

$$
 E-E_0\le\kappa_{\max}\left(6z^2+\max(w,0)+2LU_bT[a-G(a)/g(a)]\right)
 +E_0[g(1/2)/g(a)-1],
$$

where $\kappa_{\max}=\theta g(1/2)/T$, $G(a)=\int_0^a g(u)\,du$. Minimize over $a=0.001,\ldots,0.500$ in increments of 0.001. The initial credit is $B-K_{\rm pump}-E_0$. The comparison dynamics cannot stall the clock when the maximum draw bound is smaller than this credit.

| Levels | Maximum draw bound | Minimum reserve margin | Positive margins out of 108 |
|---:|---:|---:|---:|
| 3 | 103.893 | 477.488 | 108 |
| 4 | 149.322 | 432.059 | 108 |
| 5 | 235.469 | 345.912 | 108 |
| 6 | 382.175 | 199.206 | 108 |
| 7 | 613.433 | −32.053 | 104 |
| 8 | 957.048 | −375.667 | 84 |

All three areas enter here. A negative margin leaves funding unproved. It does not establish a deficit. At $M=16$ no tested case clears this sufficient condition.

## Evaluating the variance

Split the field into low levels $1,2,3$ and higher vacuum levels. Let $A$ be the low field, $H_M(u,v)=\tfrac12\sum_{n=4}^M\chi_n(u,v)$ the high vacuum kernel and $\chi_n=\sin(n\gamma)/\sin\gamma$ at angular separation $\gamma$. Orthogonal outputs with $k$ high quanta give

$$
 \langle W_M^2\rangle_f=
 \sum_{k=0}^4\binom4k^2 k!
 \int H_M(u,v)^k
 \langle{:}A(u)^{4-k}{:}\,{:}A(v)^{4-k}{:}\rangle_f\,d\mu(u)d\mu(v).
$$

Use the [previous radial moments](../HDBLAST_UNMEASURED_20261229/kick_moments.csv). Each low normal product uses variance three. Each low cross contraction in a radial angular moment contributes $\chi_n/n$ relative to a same-point pair. High factors supply $\chi_n/2$. Integrate products by counting singlets as in the [tower calculation](../HDBLAST_UNMEASURED_20261229/uv.md). The vertex mean uses the low part alone.

For each harmonic $e^{2ih\eta}$ of the free variance, multiply the coefficient by $\int_0^1g(u)e^{2ihTu}\,du$ before bounding over delays. At $x=hT$ this factor is $e^{ix}\sum_{j\ge0}a_j$, where $a_0=1$, $a_j/a_{j-1}=-x^2/[2j(2j+7)]$ by the even moments of $2u-1$. The script keeps 48 terms and checks against composite Simpson integration. Bound real Fourier sums over each time range on 512 intervals using the linear interpolation error $\Delta^2\sup|f''|/8$ and the coefficient triangle inequality. The ranges for $w$ and $U_b$ extend from release to $0.36-T$ and $0.36-T/2$ respectively.

Run **python3 -IB clock.py** to check [all 1,080 rows](clock.csv). Append **--write** to regenerate. Exact rational vacuum contractions and an independent [one-pair norm](../HDBLAST_UNMEASURED_20261229/speed.md) check each cutoff. For the pair, the level-two vacuum moment of radial power $r^{2j}$ acquires the factor $1+j(j+1)/2$ by weighting its Gaussian measure by $(2r^2-2)^2/2$. The code also matches all 72 rows of the original three-level draw table at the two common durations. Numerical estimates inherit the launch discretization, recorded moment and floating-point errors. The comparison inequalities themselves require no small-area expansion.
