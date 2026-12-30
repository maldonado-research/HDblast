# Can an adjustable reflection fraction rescue the charge?

[Study](README.md) · [Four fitted quantities](counterexample.md) · [Calculation](charge.py) · [Full table](charge.csv)

**Even if the receiver can change its mind at every instant**, a particular particle model runs short of energy when it must also match the transferred charge, emitter impulse, source program and clock history of the wave. The test needs no receiver equation of state and no measurement of the bulk energy density.

## Which models are tested?

* The receiver has two identical faces. Use one face throughout, including half of the reported net energy deposit $E$ and the reported one-face charge $W$. Work in the [two clocks](evolution.md), $C=d\tau/du>0$, over $0\le u\le0.516$. The launch consists of fresh nonnegative power $L(u)$ and passive internal charge rate $Q(u)\ge0$. The particles transport this charge as an additive label.
* Outward transport is transparent radial light. The gap starts empty. A particle reflected from the receiver either remains in transit or hits the emitter, which immediately sends its energy and charge back out radially. The inward trajectories may have any angular distribution. **No second encounter with the receiver before visiting the emitter** is allowed. Very oblique [test rays](front.md) show why this restriction matters.
* At each time the receiver absorbs a common fraction $\alpha(u)\in[0,1]$ of incident energy and charge and reflects the rest. There is no separate charge loss, emission or sorting by species. A charge-selective interaction could evade the result.

## Impulse limits how much energy can come back

Write $H$ for returning power at the emitter, $F=\int L\,du$ for fresh energy and $J=\int s^3P_s\,du$ for the integrated normal load there. The outgoing stream contributes $L+H$ to $s^3P_s$. The inbound normal pressure is nonnegative. Thus

$$
 \int H\,du\le J-F,\qquad
 \frac E2=\int\alpha\frac{L+H}{C}\,du,\qquad
 W\ge\int\alpha Q\,du .
$$

The last inequality discards all charge from reprocessed particles. Charge does not redshift. The bound on the second pass and all later passes uses $c=\inf C>0$. It gives the receiver every bit of available reprocessed energy at the most favorable clock rate.

For constant reflection $f=1-\alpha$, matching the readings requires

$$
 1-\frac{W}{\int Q\,du}\ \le f\ \le 1-\frac{Ec}{2J}.
$$

In the fine disabled run the lower bound is 0.94377 and the upper bound is 0.91573. Only the clock minimum and integrated inputs are needed here.

## Variable absorption

For any $\lambda\ge0$ in units of local energy per charge,

$$
 \boxed{\frac E2\le
 \lambda W+\int [L/C-\lambda Q]_+\,du
 +\frac{J-F}{c}.}
$$

This follows by writing $\alpha L/C=\lambda\alpha Q+\alpha(L/C-\lambda Q)$ and maximizing the last term independently at every time. A schedule that prefers high-energy, low-charge arrivals is already covered. On a discrete grid the best first-pass bound equals the energy from filling the charge budget in descending order of $L/(C Q)$, with fractional use of the final sample. Zero-charge samples are free. The code checks equality with the bound at the marginal price. That optimization only sharpens the first-pass term. The full bound deliberately relaxes the dynamics.

After inspecting the optimal prices near 24, use the **same** multiplier 24 in all nine examples. The following comparison uses one-face energies and the full time grids.

| Fine drive | First-pass ceiling | All recycled passes, at most | Required $E/2$ | Total ceiling / required |
|---|---:|---:|---:|---:|
| Disabled | 0.0139342 | 0.0015928 | 0.0163249 | 0.95112 |
| Centered | 0.0139481 | 0.0015675 | 0.0164529 | 0.94303 |
| Offset | 0.0130055 | 0.0014566 | 0.0169142 | 0.85502 |

On the nine sampled histories the shortfall ranges from **4.88% to 14.53%** after rounding. The four-endpoint fit changes the clock, impulse and charge. That fit does not require the data that fail the inequality.

## Sensitivity and scope

The small difference $J-F$ makes this diagnostic sensitive to calibration. Suppose each measured $L,Q,C,s^3P_s,E,W$ has relative error at most $\epsilon$ against the reported value, holding the quadrature weights and time pairing fixed. Set $l=1-\epsilon$ and $h=1+\epsilon$. An upper bound on the perturbed right side is

$$
 \lambda hW+\int [L/C-\lambda lQ]_+\,du
 +\frac{hJ-lF}{lc}.
$$

Indeed lower the clock rates to $lC$, use $lc$ for the recycling term and increase $J$. For the remaining dependence on the true launch power the integrand has slopes at most $1/(lC)-1/(lc)\le0$ after including the subtraction of fresh energy. Its maximum occurs at $lL$. Compare the resulting upper bound with $lE/2$. Bisection gives tolerances of about 0.186%, 0.219% and 0.573% on the fine grids. A common 0.18% allowance still excludes all nine. The [three-moment test](pressure.md) trades different measurements for larger event tolerances.

The [reduced table](budgets.csv) contains the pressure **times emitter area per solid angle**, not a density. The [script](charge.py) recomputes the comparison with 517 nodes and checks it against the full quadratures. Sampled minima, integrals and error allowances apply to the numerical records. A continuum claim needs bounds between samples and a validated clock minimum. Arbitrary absorption schedules here refer to the inequality, not a numerical evolution of every such schedule. Changing the launch, species, pairing, transport or return rules changes the comparison.
