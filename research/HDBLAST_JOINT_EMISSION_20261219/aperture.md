# How much channel capacity does the low-pass model need?

[Study](README.md) · [Spectral assumptions](modes.md) · [Control comparison](comparison.md) · [Receiver-time calculation](aperture.py)

In a stationary spherical model, let the material emit through an adjustable, lossless selector of outward bosonic modes. The selector passes low frequencies and returns the rest to the source. Let $K$ denote the ratio of **available unfiltered power at first return** to **actual full power there**. The device can use less than its available power. At the same time, limit the absolute pressure rate by $P$ per unit proper time of the emitter.

A one-unit measurement beginning at receiver age 3.671418026706 is the test. We seek the [earlier target](../HDBLAST_SOURCE_PRESSURE_20261219/match.md) of 1.0568242627433 times the mean flux of uninterrupted emission. For $P=2$, the estimated threshold is **$K\simeq31.35$**. During the low-power part of this trial the required cutoff falls to about $0.00215\,k_{\rm B}T/\hbar$ in angular frequency. A physical realization would need access to the corresponding soft modes and a mechanism for varying the selector. A hard infrared cutoff or a finite response time could change the result.

## Numerical matches

The following numbers are for an ideal entropy budget. The fraction $\alpha$ compares actual power with the junction cap. Utilization $\rho$ compares it with the available unfiltered channel power. Quantities at the turn are evaluated just before the rise. The density ratio compares stored radiation at closing with the uninterrupted reference.

| $P$ | $K$ | Wall age of turn | $\alpha$ | $\rho$ | Entropy ratio $c$ | Closing density ratio |
|---:|---:|---:|---:|---:|---:|---:|
| Free restart | 7.86679 | 3.671418 | 0.039467 | 0.007483 | 6.41408 | 0.875801 |
| 10 | 9.80992 | 3.590551 | 0.037212 | 0.005649 | 6.69189 | 0.875746 |
| 4 | 14.28381 | 3.475614 | 0.033750 | 0.003510 | 7.16338 | 0.875665 |
| 2 | 31.34750 | 3.298730 | 0.027735 | 0.001309 | 8.14444 | 0.875532 |
| 1.5 | 80.15603 | 3.188212 | 0.020722 | 0.000382 | 9.37334 | 0.875446 |

At $P=2$ the fraction has recovered to 0.990179 at opening and reaches full power at receiver age 3.675361. In the $P=1.5$ row pressure limits the initial descent until age 2.320320, then entropy limits it. The other rows follow the entropy limit throughout descent. For free restart the pressure rise takes zero time in the limit. The turning fraction in that row therefore differs from the full fraction used throughout the open window.

With the rate held at 2, increasing $K$ from 8 to 16 to 32 gives numerical mean ratios of 1.051298, 1.054497 and 1.056886. The extra capacity supplies a choice of spectrum and entropy per emitted energy. It supplies no additional energy in these comparisons.

## From the spectrum to the descending rate

Use $b,\Sigma,V,w,\alpha,f,k,\xi$ and the late bounds of the [joint comparison](comparison.md). The thermally active density is $U=\Sigma-V$, with $U\propto T^2$ and $U_*=\Sigma_*$ at first return. For a fixed number of ideal one-dimensional channels per area the power available before filtering is $B=K f_* U/\Sigma_*$. The junction requires $J=\alpha f$ and imposes $2V=(1-\alpha)w$. Set $\rho=J/B$.

Use $q$ for the upper edge of the transmitted band in units of $k_{\rm B}T/\hbar$. The [mode calculation](modes.md) gives integrated dimensionless power and entropy
$$
 E(q)=\int_0^q\frac{x\,dx}{\exp(x)-1}
     =\operatorname{Li}_2(1-\exp(-q))=\rho\pi^2/6,
 \qquad H(q)=-\log(1-\exp(-q)),\qquad S(q)=2E(q)+qH(q).
$$
The entropy allowance $c=S/E$ bounds the temperature times entropy removed per unit emitted energy. For this model the fastest permitted descent in emitter time has
$$
 p_e'=-\min\{P,(2c-1)J\}.
$$
This assumes freedom to realize the local thermodynamic bound. It does not establish reversible conversion of heat into stored energy. Reflected modes here are internal to the emitter. Only the transmitted radial energy and its outward momentum enter the gap.

### Properties of the spectra

Define the marginal ratio at the upper edge by
$$
 d_c=\frac{S'(q)}{E'(q)}=1+\frac{(\exp(q)-1)H(q)}q=c+\rho\frac{dc}{d\rho}.
$$
It is strictly decreasing. In fact $H(q)<1/(\exp(q)-1)$ by $\log(1+v)<v$ for $v>0$, and
$$
 q^2 d_c'=[(q-1)\exp(q)+1]H(q)-q<0
$$
because the bracket is positive and $\exp(q)>1+q$. Thus the band average satisfies $c>d_c>1$. Since $E(q)>q^2/(\exp(q)-1)$ by the strictly decreasing power integrand, also $c-d_c<1$. Hence $0<-\rho\,dc/d\rho<1$. At small utilization $E(q)\sim q$, $H(q)\sim-\log q$ and $c=O(1+|\log\rho|)$. This establishes the hypotheses of the joint comparison, including the exclusion of complete shutoff at any finite $K$.

### Stronger derivative bounds for this selector

Write $C_0=2A-1/A$ and $\theta=V/\Sigma=(1-\alpha)(4b-C_0)/(6b)$. Then
$$
 \rho=\frac{\alpha(4b-C_0)}{K(4b_*-C_0)(1-\theta)}.
$$
At fixed $b$ we have $0<\partial_{\log\alpha}\log\rho\le1$, so the maximum is at full power. For $K\ge2$ the bound $1.689<b<1.865$ implies $\rho<0.62$. Consequently $q<2$, because $\exp(2)>7$ and the first two terms of the dilogarithm series give $E(2)>6/7+9/49>0.62\pi^2/6$. Now $H(q)>\exp(-q)$ implies $d_c-1>(1-\exp(-q))/q>3/7$. Combining these margins,
$$
 0<-\frac{\rho}{c-1}\frac{dc}{d\rho}=\frac{c-d_c}{(c-d_c)+(d_c-1)}<0.7 .
$$
At fixed $\alpha$,
$$
 0<\partial_{\log b}\log\rho
 =\frac{4b}{4b-C_0}+\frac{(1-\alpha)C_0}{6b-(1-\alpha)(4b-C_0)}<2.7 .
$$
With $g=\partial_\xi\log b$ as in the comparison, this gives
$$
 0<(2-0.7\cdot2.7)g\le\partial_\xi\log[b^2(c-1)]\le2g .
$$
At fixed $b$, $\partial_\alpha[\alpha(c-1)]\ge d_c-1>3/7>(4b^2-AC_0)/(6b^2)$. Therefore the entropy-limited magnitude
$$
 G=\frac{k\alpha}{e}\left[6b^2(c-1)+(1-\alpha)(4b^2-AC_0)\right]
$$
increases strictly in both $\xi$ and $\alpha$ at fixed $k$, with $0<\partial_\xi\log G<3.734$. The upper bound also uses $\partial_\xi\log(4b^2-AC_0)=8b^2g/(4b^2-AC_0)$ and $g<0.643$. These sharper signs need only the ideal low-pass assumptions. The general comparison allows weaker signs.

## Why increasing capacity helps

For fixed $P\ge1.2$ and this window, the maximum mean flux in the control model is a **strictly increasing continuous function of $K\ge2$**. Larger capacity lowers $\rho$ at fixed state and power, strictly increasing $c$ when $J>0$. Thus the old history remains feasible. If the maxima were equal, an old maximizing schedule would remain optimal with the larger $K$.

This is impossible because every maximizing descent has a positive-duration segment strictly limited by entropy in this range of $P$. Otherwise the descent would run at $-P$ up to the turn. The [previous duration bounds](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md) give less than $0.064/(P-0.179)+0.064/P<0.117$ source time for the entire descent and rise, yet the window cannot open until more than 0.1275 source time has passed. The [comparison theorem](comparison.md) requires return to full power strictly inside the window. On the entropy-limited segment increasing $K$ permits a strictly faster descent, so the old schedule fails the equality characterization. Continuity follows from continuous dependence of the descending and rising arcs, transverse contact at the cap, and maximization over the same compact interval of turns. All these arguments hold locally at finite $K$ since $\alpha$ remains bounded away from zero there. A target inside the resulting range therefore has a unique capacity threshold. This does not imply uniqueness of a maximizing turn.

As $K$ tends to infinity the pressure-only optimum is the limiting value. To see this, take the same turn age as a [pressure-only optimal trial](../HDBLAST_SOURCE_PRESSURE_20261219/value.md). At large $K$ the two descents agree until the pressure bound first meets the entropy bound. There $J=P/(2c-1)\to0$ since $\rho=O(1/K)$ uniformly. With $f$ bounded away from zero on the comparison range, both fractions are then uniformly small for the rest of the descent by monotonicity. Continuous dependence for the subsequent rise and exposure gives convergence. The pressure-only optimum bounds every finite-$K$ trial from above.

For unrestricted pressure rate, descend along the entropy bound until opening and restore full power immediately. This gives a supremum. The [descent comparison](comparison.md) applies unchanged to that entire preparation because only the lower entropy rate is needed on this trial arc. Replace a competing history by full power inside the window, which can only increase its integral by the [earlier exposure argument](../HDBLAST_LATE_RECEPTION_20261219/exposure.md). With both histories then at full power the depletion gap is nondecreasing and the same cap comparison holds. Equality forces identical preparations. Arbitrarily fast finite rises at opening approach the resulting upper bound. Thus the free restart is a limit. Its value also grows strictly with $K$ by the strict change in the optimal descending rate.

## Reproduction and interpretation

Run **python3 -IB aperture.py** with SciPy, NumPy and the sibling [pressure solver](../HDBLAST_SOURCE_PRESSURE_20261219/independent.py). The [script](aperture.py) uses direct quadrature to verify the band integrals and checks the additional algebraic margins with rational arithmetic. The descending evolution uses wall time, locating the switch of the active constraint by an event. During the entropy-limited segment it integrates
$$
 \frac{d\log\alpha}{du}=-\left[(3A/e-e/A-16\Sigma)(1-\alpha)+12V+6b(c-1)/e\right]
$$
times $du/dt=bk$ to preserve positivity. The band edge is recovered by Newton inversion of $E(q)$ at each evaluation.

For a finite rate the script uses the [pressure derivative on the rise](../HDBLAST_SOURCE_PRESSURE_20261219/independent.md). Delaying the turn by a unit of wall time perturbs its initial pressure by $-[P+\min(P,(2c-1)J)]bk$ to first order. The other components of the vector field agree at the turn. The program checks the derivative against finite differences on both sides, tests nearby turns, and adjusts $K$ to match the mean. Halving the maximum wall step from 0.125 to 0.0625 changed the reported values by less than $10^{-9}$.

The script finds stationary matches numerically. The [separate search](search.md) covers the entire interval of turns at each tested capacity. Neither solver convergence nor a small search gap certifies the ODE integration error. No physical channel count, absolute temperature, kinetic relaxation or observed cosmological signal is inferred.
