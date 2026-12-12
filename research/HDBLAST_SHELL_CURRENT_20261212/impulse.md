# How large a field must a long wave build to reach the energy benchmark?

For the original $n=3$ seed, **reaching even the smaller benchmark by $t=0.011$ requires a peak RMS electric field above $3.3832\times10^6 E_0$** under the energy and drive bounds below. If the energy budget holds throughout with nonnegative product energy, this rises to **$4.106\times10^6 E_0$**, and the target cannot be reached as early as $t=0.0022137$. Here $E_0$ is the reference electric field of the homogeneous Dirac experiment. The inequalities allow an unknown current, exchange of energy in either direction, spatial structure and helicity mixing within a fixed band.

A separate bound on how much the scalar drive varies forces a large **signed** electric integral even with field reversals. For a contracting shell with $n\le 3$, its maximum RMS magnitude at fixed comoving points, multiplied by $q/\Omega$, exceeds $1.1962\times10^{13}$. One helicity alone raises that bound to $1.6917\times10^{13}$. These are necessary conditions. There is no demonstration here that the benchmark is attained, that such fields are physically available or that the energy becomes heat.

## What is being tested

We use the [Cloud 5 shell model](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_WAVE_CURRENT_20261212/study/model.md) in the pinned Cloud 6 archive. The test starts at first contact, with $t=\tau/L$ for shell proper time $\tau$, $d\eta=dt/a$ and $A=\phi'=au$, $u=d\phi/dt$. Here $a$ is the shell radius in units of $L$. Densities use $6M_4^2/L^2$ as unit. The electric scale uses the [Cloud 6 convention](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_QUANTUM_PULSE_20261212/feedback.md)
$$
M_4=2.435\times10^{18}\ {\rm GeV},\quad
L=\frac{50\times10^{-6}}{1.973269804\times10^{-16}}\ {\rm GeV}^{-1},
\qquad
E_0=\frac{\sqrt 6 M_4}{L}\sqrt{2r_0},\quad r_0=10^{-25},\quad
q=0.303,\quad \Omega=\sqrt{qE_0}.
$$

The [archived experiment](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_WAVE_CURRENT_20261212/study/plan.md) compares growth to $10^{-4}$ of the cold cut kinetic density. The [16384-step input speeds](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_GAUGE_HEATING_20261212/results.json) are $0.04000013949965573$ and $0.03885721175584633$. Both targets $u_{\rm cut}^2/20000$ exceed
$$
r_* = 7.5\times10^{-8}.
$$
We ask what must hold at or before any time $f$ when the **total wave plus products density** $r_f\ge r_*$. The old net growth criterion implies this weaker condition. The [reservoir-only criterion](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_WAVE_CURRENT_20261212/study/drain_plan.md) also implies it when the remaining contributions are nonnegative. The scalar and the emitting systems are excluded from $r$.

### Which assumptions matter

1. Use an absolutely continuous history with $4.69\le a\le4.71$, constant $|B|\le B_*=5.202\times10^9$ and initial $0\le r_i\le10^{-60}$, with no initial products. For peak estimates take $t_f\le0.011$, hence $\eta_f\le0.011/4.69<S=0.002346$. The impulse and earliest-time bounds do not need this deadline.
2. Use real transverse commuting patterns on the unit three-sphere, orthonormal in the volume average, in a fixed basis. Allow any multiplicities with $2\le n\le N$ and helicity $\lambda=\pm1$. Use a **signed** magnetic coefficient $X=\lambda n Q$, electric coefficient $Y=Q'$ and fixed self-adjoint curl $\mathcal C=\operatorname{diag}(\lambda n)$, where $Q$ denotes the modal potential called $q$ in Cloud 5. Then $X'=\mathcal C Y$, $\|\mathcal C\|\le N$. The original code uses unsigned $nQ$ and places the common helicity sign in $B$. The scalar drive $A$ must be spatially uniform.
3. For $U_i=a_i^4 r_i$ and $W(\eta)=B\int_0^\eta A X\cdot Y\,d\xi$, assume $a^4r\le U_i+W$ at $f$ and, for the clock bounds, at every earlier time as well. The Cloud 5 radiation-like reservoir gives equality, including with internal damping. More generally, the sector continuity equation with only scalar input gives $(a^4r)'=B A X\cdot Y+a^4(a'/a)(r-3p)$, where $p$ is the sector's mean pressure. Contraction and $p\le r/3$ suffice. Extra incoming power, transfer through untracked modes or a change in stress can invalidate this budget.
4. For signed impulses take $A_i=0$ and $|A_f|+\operatorname{TV}_{[0,f]}(A)\le1.5$, where TV denotes total variation in conformal time. This implies $2|A(\eta)|\le |A_f|+\operatorname{TV}(A)$ at every intermediate time by splitting the variation there. For the path length, peak and clock only $|A|\le0.75$ is needed. A nonnegative rise from zero followed by a nonnegative fall has $|A_f|+\operatorname{TV}(A)=2\max A$. More complicated drives must be tested separately.
5. For the clock and the stronger peak only, also assume $|Y|^2/2\le a^4r$ throughout. This follows from nonnegative product energy and the Maxwell field energy $(|X|^2+|Y|^2)/2$. Renormalized or interaction energy can require a different estimate. Monotone contraction is required for the changing-radius impulse proof below.

The trajectory conditions concern the solution with the actual current. They cannot be inferred from an unperturbed scalar trajectory. In particular a finite set of samples alone cannot certify an upper bound on total variation.

### How the archived inputs enter

In the [arrival patch](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_WAVE_CURRENT_20261212/study/feedback.patch) the zero initialization leaves the scalar entries at indices 6 and 7 zero, so $A_i=0$. In [Wave.start](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_WAVE_CURRENT_20261212/study/waves.py) there are $d=2m$ slots for $m$ shells, $s=\sqrt{2U_i/d}$, and each shell starts with $(s,0)$ and $(0,s)$ in its magnetic and electric slots. Thus $|X_i|=|Y_i|=a_i^2\sqrt{r_i}$. Purely magnetic or purely electric data rescale the occupied slots by $\sqrt 2$. The proofs allow any split with
$$
|X_i|\le P_0=\sqrt{2U_i}\le \sqrt{2\cdot4.71^4\cdot10^{-60}}<3.14\times10^{-29}.
$$

The [coupling conversion](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_GAUGE_HEATING_20261212/vacuum.py) with $\alpha=0.05$, $\kappa=10^{-5}$ satisfies
$$
B^8=\frac{6(M_4 L)^2\alpha^8(K/\kappa)^4(16/30)^3}{256\pi^2}.
$$
This puts $K=1000$ and smaller nonnegative $K$ within the stated coupling bound. The $N=3$ column covers the primary seed and the $N=6$ column includes the archived $3,4$ and $3,4,5,6$ bands. The bounds allow the $10^{-70}$ sensitivity seed. The $10^{-50}$ and $K=10000$ tests need new numerical constants. No source of the prescribed initial waves is derived.

## Signed impulse and path length

Write $I(\eta)=\int_0^\eta Y\,d\xi$, $M=\max_{[0,f]}|I|$ and $\ell(\eta)=\int_0^\eta |Y|\,d\xi$. The norm is the Euclidean norm of the complete coefficient vector. $M$ allows cancellations, while $\ell_f$ counts every change. Define $b=|X_i|$, $\beta=0.75 B_*$ and $U_*=4.69^4 r_*$. Every successful history needs $W_f\ge U_*-U_i$.

| Strict lower bound | $N=3$ | $N=6$ |
|---|---:|---:|
| $M$, both signs allowed | $5.56800\times10^{-8}$ | $3.93717\times10^{-8}$ |
| $M$, one sign only | $7.87435\times10^{-8}$ | $5.56800\times10^{-8}$ |
| $\ell_f$, both signs allowed | $7.87435\times10^{-8}$ | $5.56800\times10^{-8}$ |

By Faraday's law $X=X_i+\mathcal C I$. Self-adjointness gives
$$
D=X_i\cdot I+\tfrac12 I\cdot\mathcal C I,\qquad D'=X\cdot Y,\qquad
W_f=B\left(A_fD_f-\int_0^f D\,dA\right).
$$
As $D_i=0$, $|D|\le b M+N M^2/2$ gives $|W_f|\le 2\beta(b M+N M^2/2)$ for arbitrary mixtures, even if the scalar reverses.

For a single positive helicity, $\mathcal C\ge 2\,{\rm Id}$, so $D\ge |I|^2-b|I|\ge-b^2/4$. For a single negative helicity the same lower bound holds for $-D$. The signed measure $A_f\delta_f-dA$ has total mass $A_i=0$ and total variation at most $1.5$. Its positive and negative parts therefore each have mass at most $0.75$. Bounding the integral by this mass times the range of $D$ gives
$$
|W_f|\le\beta\left(b M+\tfrac12 N M^2+b^2/4\right).
$$
For the path length, use $|X|\le b+N\ell$ directly. Any helicity mixture obeys
$$
|W_f|\le\beta\int_0^f(b+N\ell)\ell'\,d\eta
=\beta(b\ell_f+N\ell_f^2/2).
$$
Substituting any displayed lower endpoint into its work ceiling leaves $U_i+|W_f|<U_*$. This proves the strict inequalities.

## Electric field units and the varying radius

In a fixed comoving orthonormal frame the physical field coefficients are $\sqrt6 M_4 Y/(La^2)$ up to an overall sign, and $d\tau=La\,d\eta$. By orthonormality of the patterns the volume RMS norm of the time integral is the norm of its integrated coefficients. Define the fixed-radius comparison and the actual proper-time quantity
$$
J_{\rm ref}=\frac{q\sqrt6 M_4}{4.7\,\Omega}M,\qquad
J_{\rm prop}=\frac q\Omega\max_{\tau\le\tau_f}
\left\|\int_0^\tau \mathbf E(\tau',\cdot)\,d\tau'\right\|_{\rm RMS}
=\frac{q\sqrt6 M_4}\Omega\max_{\eta\le\eta_f}
\left|\int_0^\eta\frac{Y}{a}\,d\xi\right|.
$$
At a maximizer $\eta_m$ of $|I|$, integration by parts and nonincreasing $a$ give
$$
\left|\int_0^{\eta_m}\frac Ya\,d\xi\right|
=\left|\frac{I(\eta_m)}{a(\eta_m)}-\int_0^{\eta_m} I\,d(1/a)\right|
\ge \frac{M}{a(\eta_m)}-M\left(\frac{1}{a(\eta_m)}-\frac{1}{a_i}\right)
=\frac{M}{a_i}\ge \frac M{4.71}.
$$

| Strict lower bound | $N=3$ | $N=6$ |
|---|---:|---:|
| $J_{\rm ref}$, both signs allowed | $1.1987\times10^{13}$ | $8.4767\times10^{12}$ |
| $J_{\rm ref}$, one sign only | $1.6953\times10^{13}$ | $1.1987\times10^{13}$ |
| $J_{\rm prop}$, both signs allowed | $1.1962\times10^{13}$ | $8.4587\times10^{12}$ |
| $J_{\rm prop}$, one sign only | $1.6917\times10^{13}$ | $1.1962\times10^{13}$ |

These norms can peak before the target. They integrate at fixed comoving points. A moving charge samples changing positions and feels magnetic forces as well. For several commuting colors the norm sums all components, and a particular probe may project onto only part of it. The chosen $q$ supplies a comparison scale. Neither the probe coupling nor the canonical momentum range required in a local simulation follows from these norms.

## Peak field and the earliest possible time

Let $R_E=\max_{\eta\le\eta_f}\|\mathbf E\|_{\rm RMS}/E_0$. The deadline alone gives $\ell_f\le S\,4.71^2\sqrt{2r_0}\,R_E$ under the path-length hypotheses.

| Strict lower bound for either helicity or both | $N=3$ | $N=6$ |
|---|---:|---:|
| $R_E$ by path length | $3.3832\times10^6$ | $2.3922\times10^6$ |
| $t_f$ with the prefix energy bound | $0.0022137$ | $0.0015759$ |
| $R_E$ with both deadline and prefix energy bound | $4.106\times10^6$ | $2.731\times10^6$ |

For the last two rows put $P=\sqrt{2(U_i+W)}$. The extra energy hypothesis gives $\ell'=|Y|\le P$. With $c=\sqrt{\beta N}$,
$$
P'\le\beta(P_0+N\ell),\qquad \ell'\le P .
$$
Indeed $W'=BA X\cdot Y\le\beta(P_0+N\ell)|Y|$. To allow zeros use $\sqrt{2(U_i+W)+\epsilon^2}$ throughout the comparison and then send $\epsilon\downarrow0$. The comparison system with equalities has nonnegative off-diagonal coefficients, hence a nonnegative matrix exponential. Starting at $\ell=0$ and $P=P_0$ gives
$$
P(\eta)\le P_0\cosh(c\eta)+\frac{\beta P_0}{c}\sinh(c\eta)
\le H_0 e^{c\eta},\qquad H_0=\frac{P_0}{2}(1+\beta/c).
$$
The second inequality uses $\beta/c>1$. A target requires $P_f^2\ge2U_*$. At the tabulated clock bounds $t_b$ one still has $H_0^2<2U_*e^{-2ct_b/4.69}$. Since $\eta_f\le t_f/4.69$, this excludes all $t_f\le t_b$.

The same comparison limits the contribution of the early interval to the path length. Choose $\eta_s=0.000420$ for $N=3$ and $0.000300$ for $N=6$. These lie before $t_b/4.71\le\eta_f$. Then
$$
\ell_f\le \int_0^{\eta_s}H_0 e^{c\eta}\,d\eta
+(S-\eta_s)4.71^2\sqrt{2r_0}\,R_E
\le \frac{H_0 e^{c\eta_s}}{c}+(S-\eta_s)4.71^2\sqrt{2r_0}\,R_E .
$$
The last row follows by comparing this with the required path length. The small initial seed limits how much of the required integral can accumulate early.

## Recheck

Run `python -I -B impulse.py` to verify the comparisons and [stored decimal endpoints](impulse.json). The [checker](impulse.py) uses exact rational arithmetic with $\pi>333/106$ for the coupling and integer square-root brackets for $c$. For $0\le x<2^{36}$ it bounds $e^{-x}$ from below by $(1-x/2^{36})^{2^{36}}$ with 36 downward-rounded squarings at scale $10^{80}$. Positive powers and squared comparisons remove the remaining radicals. The archive inputs are transcribed constants. This recheck certifies the arithmetic conditional on the hypotheses and does not sample or evolve a trajectory.
