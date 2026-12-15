# Split kinetic energies with a common production shell

[Study guide](README.md) · 15 December 2026 UTC · [Rational calculation](split.py)

**All 30 small-spread exclusions from the earlier arbitrary-pair-coherence calculation survive** when the split masses also enter the free kinetic stress and the signed field source. The calculation keeps one common crossing surface. It permits arbitrary compatible pair phases and arbitrary unitary rotations of the surviving particles. The nine earlier mixing exclusions all hold for $0\le B\le0.1$.

The useful change is to count **all outgoing particles at each production event**. A temporary basis rotation then bounds injection even if production rotates the dark projector. Returning to the physical projector costs at most three states per shell. The stronger numerical exclusions below reflect a change in the proof. They give no evidence that the new stress model actually takes longer to heat.

## 1. What changes in the stress and field energy

Keep the [expansion](expansion.md) and [paired-jump](pairs.md) assumptions except where changed below. Write $N=160$, $f=157/N$, $\mu=0.01$, $\kappa=\sqrt{1-4\mu^2}$, $g=5.1\times10^{-7}$, $1.477<\beta<1.478$, $n=\log a$. For blocks of size $b=54,53,53$, let $r_j=1+\Delta[j/(b-1)-1/2]$. A comoving shell $y$ crosses at $a=y$. Now use each species energy in the stress,

$$
 p=\frac{\kappa y}{2a},\qquad h_j=\sqrt{p^2+\mu^2r_j^2},\qquad
 dC=\frac{2\kappa^3 y^2}{N\beta}\,dy,\qquad
 D=\int\sum_j a h_j F_{jj}\,dC.
$$

The corresponding pressure in the same comoving units replaces $a h_j$ by $ap^2/(3h_j)$. Traces and diagonal occupations in scalar quantities denote averages over equally weighted charge and spin sectors. Assume a regular nonnegative solution with this free kinetic stress, pressureless field $J$, visible radiation $V$ and constant hidden radiation $W$. Heavy and visible sectors start empty. As before $399<J_i=400-W<400$, $Y=aJ+D+V$, $q=\sqrt{Y+W}/a^2$. Since the heavy stress trace lies between zero and the heavy energy, conservation still gives $J\le Y_{,a}\le Y/a$, $Y\le aJ_i$ and $20/a^2\le q\le20/a^{3/2}$.

At the jump keep the common $s=1-\exp[-\beta J/(\kappa^2a^3q)]$. The operator row is $(\sqrt{1-s}\,U,\sqrt s\,V_{\rm pair})$ on annihilators and partner creators, with arbitrary compatible unitaries. Impose the Pauli inequalities on the full incoming particle–hole covariance. Pair each sector with an equally weighted partner. Put $T^\pm=\mathrm{tr}F^\pm$. Replace the field equation by the energy-weighted jump law

$$
 w_j=2h_j\big|_{a=y}=\sqrt{1+4\mu^2(r_j^2-1)},\qquad
 \delta T_E=\sum_j w_j(F^+_{jj}-F^-_{jj}),\qquad
 J'=-\frac{\kappa^3a^3}{N\beta}\delta T_E .
$$

Thus $\delta T_E dC=-2\,dJ$. This uses the outgoing and incoming occupations including interference. The jump can return energy to the field. For $\Delta\le10^{-4}$ use $\varepsilon=2.01\times10^{-8}$ and $\mu_*=0.0099995$. Direct squaring gives $|w_j-1|\le\varepsilon$ and $\mu r_j\ge\mu_*$. Consequently

$$
 |\delta T_E-(T^+-T^-)|\le N\varepsilon,\qquad
 \delta T_E\le(1+\varepsilon)T^+.
$$

The second inequality avoids a relative-error assumption when positive and negative changes cancel. It implies $J\ge J_i-(1+\varepsilon)(a^3-1)/(3\beta)$. Integrating $Y_{,a}\ge J$ and using monotonicity gives $a^2q\ge b(a)$, where $b(a)$ is $20,46,58,60$ on successive intervals cut by $6,10,12$. Indeed at each new left endpoint the script checks

$$
 399a-\frac{1+\varepsilon}{3\cdot1.477}
 \left[\frac{a^4-1}{4}-(a-1)\right]>b(a)^2.
$$

This prescription balances total energy at the common jump. It does not derive that surface from a microscopic oscillating field. For unequal masses a single sharp shell need not coincide with all two-body resonances.

## 2. A lower bound for the entire outgoing trace

Use the [dispersion and leakage estimates](expansion.md) and [free spinor correction](connection.md) between jumps. In the chiral vertex model use $B=0$. In the local rate alternative use the cap $4G\mathbb E|t|\le B\le16$ with $G$ the block's total rate. Write $k=1+B/5$, $R=(2+\Delta)/(2-\Delta)$ and

$$
 e_\Delta=\tfrac94(R-1)+6(R-1)[0.786+(R-1)/4]+0.006.
$$

For $d=\mathrm{tr}(QF)$ averaged across sectors, its net change on one jump-free interval is bounded by $e_\Delta$ plus the integral in $n$ of

$$
 \frac{3k\rho\Delta}{gq}\min\left(\frac\mu2,\frac{\mu^2a}{\kappa y}\right),
 \qquad \rho=0.59 .
$$

Here $Q$ is the current physical dark projector of rank 157. This allowance includes rotation and, for the chiral model, the free Dirac connection. The latter uses the same $q$ and logarithmic derivative bounds as before. Define $\mathcal R_{L}(A)=\int_1^A [20/b(a)]L'(a)\,da$ with ordinary derivative in $a$. Then on $1\le y\le16$,

$$
 d^-\le e_\Delta+
 \frac{k\rho\mu^2\Delta}{20g\kappa y}\mathcal R_{a^3}(y)\le d_0.
$$

The ratio $\mathcal R_{a^3}(y)/y$ increases on each piece by the derivative test in the code. The table below uses $k\le4.2$ even if the particular run has a smaller cap. Also $T^-\le3+d_0$.

In each sector project the **outgoing** row onto $\widetilde Q=U Q U^\dagger$. In the state norm summed over modes and sectors, its survival term has squared norm $(1-s)d^-$. The partner-creation term has squared norm at least $s(157-T^-)$ because the complementary subtraction from the hole identity has trace at most the partner's incoming trace. The reverse triangle inequality gives

$$
 \boxed{T^+\ge\mathrm{tr}(\widetilde Q F^+)\ge
 g_*(s)=\left[\sqrt{s(154-d_0)}-\sqrt{(1-s)d_0}\right]_+^2.}
$$

Here $[z]_+=\max(0,z)$ and the middle trace is averaged. This argument works for mixed states by taking the direct sum of the state inner products. No relation between $U$ and the physical dark projector is used. We retain only the bound on $T^+$. For the subsequent loss argument $d^+\ge T^+-3$ always holds in the actual physical projector.

## 3. A monotone quantity even when the field refills

Define $Z(a)=\int_1^a T^+(y)dC(y)$ and the upper shell volume $V_a=2(a^3-1)/(3N\cdot1.477)$. The field satisfies $J(a)\ge399-(1+\varepsilon)Z(a)/2$. Step in $\tau=a^{3/2}$ from 1 to 64 in increments of $1/64$. Given a lower bound $L$ on $Z$ at the left endpoint, put $C_*=L+N\delta V$, with $\delta V$ the increase of $V_a$. Either $Z$ exceeds $C_*$ at the right endpoint, or by monotonicity $Z\le C_*$ throughout the step. In the second case, writing $\tau_1$ for the right endpoint,

$$
 z=\frac{1.477[399-(1+\varepsilon)C_*/2]}{20\tau_1}>0,\qquad
 s\ge s_*=1-\left(\sum_{j=0}^8 z^j/j!\right)^{-1}.
$$

This uses $q\le20/a^{3/2}$. Since $g_*$ is nondecreasing, in both cases we may add $g_*(s_*)\delta V\,0.99979^3(1.477/1.478)$ to $L$. This increment never exceeds $N\delta V$. Round square roots outward and the lower bound down to units of $10^{-8}$. Start at zero. The protected budget $U_0$ subtracts $(3+0.007)V_{16}$ at the end. This reserves three bright directions and the **single post-jump** endpoint cost per tracked shell because $e_\Delta<0.007$.

| Maximum spread | $d_0$ | $Z(16)$ lower bound | $U_0$ |
|---:|---:|---:|---:|
| $10^{-4}$ | 0.26 | 556.03245568 | 521.29519264 |
| $10^{-5}$ | 0.032 | 580.03654994 | 545.29928690 |
| $10^{-6}$ | 0.009 | 586.08272076 | 551.34545772 |
| $10^{-8}$ | 0.0061 | 587.28682281 | 552.54955977 |

## 4. Visibility tests with unequal masses

If $V/Y\ge0.99$ then $J<4$ and $D<4a$. Put $x=\min(z,A)$ and $G_z(A)=3x^5-5x^3+2+5(x^2-1)(A^3-x^3)$. Integrating the momentum bound with $dC\,d\log a$ as in the expansion study gives dispersion loss on shells up to $z$ of at most $0.0049 k\Delta\,\mathcal R_{G_z}(A)$. At a proposed crossing through 16, use $Z\ge2(J_i-J)/(1+\varepsilon)$ on the crossed shells. After the bright and endpoint costs and this dispersion loss, their dark count would exceed 753. Then $D\ge a\mu_*\,753>4a$, contradicting the visibility requirement $D<4a$.

After 16 use only shells through 16. For a positive lower bound $u$ on their surviving dark count, each of the following tests suffices.

* **Kinetic floor.** The energy is at least the integral of $\sqrt{(a\mu_*)^2+(\kappa y/2)^2}$ against the dark count. This uses the smallest eigenvalue of the energy operator and Pauli positivity, so $h$ need not commute with $Q$. The scalar count per shell is at most $fN$. Filling the smallest momenta first, allowing even $y<1$, gives integrated momentum at least $(3/8)(3\beta/(2f))^{1/3}u^{4/3}$. The triangle inequality for integrated mass and momentum gives a contradiction if
$$
 (\mu_* A u)^2+\left(\tfrac38\right)^2
 \left(\frac{3\cdot1.477}{2f}\right)^{2/3}u^{8/3}\ge(4A)^2 .
$$
Use either $u=U_0-0.0049 k\Delta\,\mathcal R_{G_{16}}(A)$ or $u=U_0-5013 k\Delta\,\mathcal R_{a^2-1}(A)$, the latter from the mass bound over the full early volume. Both estimates decrease with $A$ and the test after division by $A^2$ is stronger at earlier times.

* **Feedback.** Define $X(a)=U_0-200520 k\Delta\int_1^a d\log x/q(x)$ from the same mass bound. For $a\ge16$ it is a lower bound on the tracked count. Until contact with $4/\mu_*$, one has $q\ge\sqrt{\mu_* X}\,a^{-3/2}$, also valid before 16 because $20^2/16\ge\mu_* U_0$. Integration then gives
$$
 \sqrt{\mu_*}X^{3/2}\ge \sqrt{\mu_* U_0^3}-200520 k\Delta(a^{3/2}-1).
$$
Consequently $200520 k\Delta A^{3/2}\le\sqrt{\mu_* U_0^3}-8/\mu_*$ excludes contact through $A$. This differentiates a comparison function, never a bound on a net endpoint error.

## 5. Exact integer comparisons

Run **python3 -I -B split.py**. The script uses rational arithmetic and integer square roots. It checks every integer listed and failure of the three selected sufficient inequalities at its successor, with the feedback square root rounded down. Successor failure places no upper bound on the actual time. All entries exceed their counterparts in the earlier 30-case pair-coherent table. Run **python3 -I -B split_check.py** for an [independent numerical replay](split_check.py) using 60-digit arithmetic and Boole quadrature. It checks all four injection budgets and the three tests at each deadline and its successor.

| Spread | $B=0$ | $B=0.1$ | $B=1$ | $B=4$ | $B=16$ |
|---|---:|---:|---:|---:|---:|
| $10^{-4}$ | 119 | 119 | 113 | 100 | 77 |
| $10^{-5}$ | 242 | 241 | 230 | 204 | 158 |
| $10^{-6}$ | 476 | 473 | 451 | 401 | 314 |
| $10^{-8}$ | 3,955 | 3,903 | 3,502 | 2,672 | 1,524 |
| $10^{-10}$ | 85,211 | 84,093 | 75,458 | 57,585 | 32,733 |
| $10^{-12}$ | 1,835,815 | 1,811,738 | 1,625,704 | 1,240,644 | 705,227 |

For completeness the three wider grids at $\Delta=0.1,0.01,0.001$ retain their earlier exclusions through $12,19,30$ respectively for $B\le1$. In the jump weights use $\varepsilon=2.1\times10^{-5}$, which preserves all three background floors. Set $\mu_-=\mu(1-\Delta/2)$ and use $\rho=0.62$. At a candidate crossing the inequalities $J+\mu_- U\le0.01J_i$ and $Z\ge2(J_i-J)/(1+\varepsilon)$ require
$$
 (3+e_\Delta)V_A+0.00515 k\Delta\,\mathcal R_{G_\infty}(A)
 \ge\left[\frac2{1+\varepsilon}-\frac{0.01}{\mu_-}\right]399 .
$$
The omitted coefficient of $J$ on the right is positive. The checked upper values of the left side are below 200, 215 and 380, respectively, while the required lower values exceed 377, 396 and 398.

The remaining assumptions include free kinetic stress even in the presence of pair correlations, a common imposed production surface, positivity, and the stated portal or local rate law between jumps. A split production surface, renormalized stress or backreaction on the optical probability would require a new argument.

When using the [thermal phase correction](cold.md) check its additional projected transfer first. See [a sufficient criterion](warm.md). A positive solution of the stress model is an assumption throughout.
