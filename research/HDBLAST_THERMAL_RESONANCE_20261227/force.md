# Can a different beam deliver the same normal force?

[Study](README.md) · [Exact calculation](force.py) · [Row equations](angular.md) · [Shell pressure law](../HDBLAST_RADIATION_STORAGE_20261226/budget/budget.md)

**Changing the angular profile alone still fails for the nominal resonator bank under a local thermal supply law.** Keep the power in each branch and the total normal force, and allow the two branches to illuminate completely different parts of the cone. The proof uses the interval before steering. It covers the original gradual launch and short causal averages, assuming the thermal material equation and storage that preserves direction.

For rays at the same power, a smaller normal force requires more oblique emission. Weighting the energy balance toward those directions reveals a shortage. The weighted stored energy has to rise over the interval, while the available thermal power forces it to fall.

## What may vary

Use the parallel rows in the [angular test](angular.md) with $|d|^2\le0.032$, $u=1/\sqrt5$, energy lifetimes $w\tau$ for $w=1,2$, and $\tau=0.00016$. The pressure of stored radiation is one third of its energy density. No new hot inputs, intermediate stores, or transfers across directions are allowed. Detunings, phases, angles of rotation within the row cap and incident correlations are unrestricted. Write $X,Y,B$ for incident power, emitted power and storage, summed over rows per proper area. A subscript $w$ restricts a quantity to one lifetime branch.

Use $q=\sin^3\theta$, $D(q)=1-\sqrt{1-q^{2/3}}$, $\ell=10^{-8}$, $e=1.8$, $\Sigma_r=0.10278215$, $A=\sqrt{1+e^2}$ and $g=3A/e-e/A$. Write the unsmoothed full-power solution through age 0.52 as
$$
 \Sigma_i=\frac{A-\sqrt{A^2-8/e^2}}{2e},\quad
 \Sigma=\frac{g}{8+(g/\Sigma_i-8)\exp[g(s-0.05)]},\quad
 J=\Sigma(g-8\Sigma),\quad f=\frac{1.01J}{800(\Sigma/\Sigma_r)^{5/2}} .
$$
We start with the unsmoothed case on $[s_0,s_2]=[0.10001,0.52]$. Keep the original outer limit $Q=\ell+1.25 f$, allowing even the inner angles down to zero. Inputs, outputs and the initial stored field must be inside this growing cone. The required total moments are
$$
 Y_1=Y_2=J/2,\qquad
 \int D(q)\,dY(q)=J\bar D,\qquad
 \bar D=\int_0^1 D(\ell+fG(v))\,dv ,
$$
where $G(v)=v+[v^{1/3}+1-(1-v)^{1/3}]/8$. Thus the total outward normal stress is $J(1-\bar D)$. The pattern represented by $G$ enters only through that single moment.

The [junction](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) sets the thermal material density to
$$
 U=\Sigma(1-\chi\bar D)-2 B/3,\qquad
 \chi=\frac{e(g-8\Sigma)}{6(A-2e\Sigma)}.
$$
Use the [initial pressure ceiling](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md) $B(s_0)<0.0002435 J(s_0)$. Assume the field incident on the rows is limited locally by fresh thermal scalar ports at temperature $10^6\sqrt{U/\Sigma_r}$. This instantaneous input bound is a model assumption in time-dependent operation.

## Storage lowers the thermal ceiling

For $p_w=0.032+0.7744/(2w+0.8)$, the row inequalities give
$$
 Y+1.6 B'\le0.8X,\qquad B'\le2B/\tau+X-Y_1/p_1-Y_2/p_2.
$$
Both inequalities also apply at each angle. Put $L=(1/p_1+1/p_2)/2$ and $v_0=0.0005$. The gross full-cone supply is $X\le1.264J$ even if $U$ is replaced by $\Sigma$. The [thermal count](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md) uses $e\,10^6\sqrt{\Sigma/\Sigma_r} Q^{1/3}>70000$ and $f>0.00005$, which hold throughout. Since $J'/J\ge-2.56$, integrating the second inequality over the next $v_0$ gives
$$
 B(s)\ge\frac{\tau}{2}(1-\exp[-2v_0/\tau])(L-1.264)(1-2.56v_0)J(s)>1.4\tau J(s)
$$
through $s_1=s_2-v_0=0.5195$. This lowers the upper bound on $U$ without fixing the actual storage history.

## A moving angular weight

Take $q_c=\ell+0.01 f$ and $P(q,s)=[D(q)-D(q_c)]_+$. A weighted quantity such as $B_P$ denotes $\int P\,dB$. The weight decreases at every fixed direction as $f$ grows. Its time derivative contributes a nonpositive term to $B_P'$. Hence
$$
 1.6 B_P'\le0.8 X_P-Y_P,\qquad
 B_P'\le 2 B_P/\tau+X_P-Y_{1,P}/p_1-Y_{2,P}/p_2.
$$
Only the target moments and cone edge are needed to get
$$
 Y_P\ge J[\bar D-D(q_c)],\qquad
 Y_{1,P}\le J[D(Q)-D(q_c)]/2 .
$$
In the second inequality for storage one can therefore bound the output cost from below by $Y_P/p_2-(1/p_2-1/p_1)J[D(Q)-D(q_c)]/2$. This gives the fast branch the most favorable allowed share of oblique rays.

For the input use an upper bound $U_m\ge U$ from the storage estimate, or simply $U_m=\Sigma$ in the last window. For $q\ge q_c$ the thermal cap gives
$$
 X_P\le1.00004\cdot800(U_m/\Sigma_r)^{5/2}
 \int_{q_c}^{Q}[D(q)-D(q_c)]\,dq .
$$
To verify the small correction for [discrete harmonics](../HDBLAST_THERMAL_BANDS_20261226/modes.md), take $h=(e\,10^6\sqrt{U_m/\Sigma_r}\,q^{1/3})^{-1}<0.000075$ and $F_k(x)=x^k/(\exp x-1)$. The angular sum is $h\sum_{n\ge2}(F_4+h^2 F_2)(h\sqrt{n^2-1})$. Each sample is in its cell $[(n-1)h,nh]$, so its excess above the integral is bounded by $h$ times total variation. The maximum of $F_4$ is below 5 because the positive root of $4(1-\exp(-x))=x$ exceeds 3.92 and $x^3(4-x)$ decreases there. The maximum of $F_2$ is at most 2. The resulting relative excess is below $[10h+h^2(3+4h)]/24.88<0.00004$. Both branch inputs share this one supply.

## Does smoothing the launch help?

The same test covers a common fixed positive average of total mass one over delays from zero to $\delta=0.00001$. Write brackets for this average. The two required branch powers become $\langle J\rangle/2$, and the combined angular moment is $\langle J\bar D\rangle$. Keep the larger, undelayed cone $Q(s)$ and the same weight $P$. The initial ceiling uses $\langle J\rangle(s_0)$.

Every contributing age is at least 0.10. From $|J'/J|=|16\Sigma-g|<1$, the delayed power is between $0.99999J$ and $1.000011J$. At a fixed target quantile $q=\ell+fG(v)$, the bounds $0<f'/f<3.84$ and $qD'/D<0.67$ give $\bar D(s-r)\ge0.999973\bar D(s)$ for $0\le r\le\delta$. The lower bound on $Y_P$ thus becomes $0.99999J[0.999973\bar D-D(q_c)]$. The upper bound on $Y_{1,P}$ gains a factor of 1.000011.

The [averaged junction](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md) uses
$$
 U=\langle\Sigma\rangle-
 \frac{e[\langle J\bar D\rangle+8\operatorname{Var}(\Sigma)]}
 {6(A-2e\langle\Sigma\rangle)}-2B/3.
$$
The variance is nonnegative. Because $\Sigma\le\langle\Sigma\rangle\le\Sigma+0.205\delta$, this gives
$$
 U\le\Sigma+0.205\delta-0.99996\chi\Sigma\bar D-2B/3.
$$
Even granting $U_m=\Sigma+0.205\delta$ increases the gross power bound by a factor below $1.00005$. The same harmonic padding applies at the higher temperature. Replacing $L-1.264$ by $0.99999L-1.00005(1.264)$ preserves $B>1.4\tau J$ through $s_1$, still relative to the undelayed $J$. Use this in the tighter bound on $U$ through $s_1$ and the gross bound thereafter.

## Numerical inequalities with rational bounds

The [checker](force.py) uses 80 closed time cells from $s_0$ to $s_1$, with one last cell $[s_1,s_2]$. All displayed conclusions use outward bounds, including the sign of the integrated difference. To keep small differences between large moments, normalize each moment by the same $r/2$ at each age, with $r=f^{2/3}$ and $z=\ell/f$. On $0\le x\le1.25+z$,
$$
 x^{2/3}+0.25r x^{4/3}\le\frac{2D(fx)}r\le x^{2/3}+0.251r x^{4/3}.
$$
The second coefficient is $(1+\sqrt{1-rx^{2/3}})^{-2}$ before rounding, with $rx^{2/3}<0.004$. Integrate the upper polynomial in fractional powers from $0.01+z$ to $1.25+z$, subtracting the cut value conservatively. To bound the target from below use
$$
 2\bar D/r>0.70236+0.77z+0.53r/4 .
$$
A lower sum with 100,000 equal cells gives $\int G^{2/3}>0.70236$. Jensen's inequality with mean $G=0.625$ bounds the derivative in $z$ below by $(2/3)(0.6252)^{-1/3}>0.77$ and gives $\int G^{4/3}>0.53$. The checker bounds roots using integers and the exponential using the series through degree 24 plus twice the first omitted term.

| Constraint | Weighted energy per proper area |
|---|---:|
| Initial bound from the pressure ceiling times the largest initial weight | $B_P(s_0)<3.68\times10^{-8}$ |
| Required by integrating the second weighted inequality over the final window | $B_P(s_1)>3.72\times10^{-8}$ |
| Change from the first weighted inequality without smoothing | $B_P(s_1)-B_P(s_0)<-5\times10^{-9}$ |
| Change allowing any of the specified averages | $B_P(s_1)-B_P(s_0)<-3\times10^{-9}$ |

The first two bounds hold in both cases and force an increase. Both estimates of the change require a decrease. The numerical gap is in the normalized shell model. It gives no observational limit on a higher-dimensional event. A wider supply cone, a different coupling or pressure law, direction-changing storage, and delayed reuse of reflected radiation require separate tests.

## Independent check and a sensitivity test

For the unsmoothed history the [numerical calculation](moment_check.py) integrates the density equation from age zero using DOP853. It evaluates the angular integrals and both time integrals with Gauss–Legendre quadrature at 48, 96 and 192 nodes, splitting the target quantile into two cubic substitutions at the endpoints. It uses the exact deficit function, the same conservative 1.00004 port factor, and the lower inventory estimate in the thermal ceiling. The last refinement changes the following quantities by less than 1e-14 in model units.

Let the gap be the required terminal floor minus the initial ceiling minus the allowed change. A positive gap excludes the source. With the material heat budget the numerical gap is about 1.08649 × 10⁻⁸. If the full gross density is made available as heat in the input integral, the same diagnostic gives about −3.08766 × 10⁻⁸. This second run deliberately drops the subtraction for both the junction stress and stored radiation. It shows the test is sensitive to the assumed heat supply. A negative gap leaves the source undecided.

The calculation treats source ages and surface densities as dimensionless model quantities. It establishes no measured pressure deficit. A physical test would need a material model connecting stored excitation, heat and pressure, and a transport law for the returning field.
