# When does a slow decay erase the hidden radiation?

[Study guide](README.md) · [Constant fractions](constant.csv) · [Short transients](weights.csv) · [Changing the force](handoff.md)

**A slow decay dilutes radiation that was already present. It can also replace that radiation.** The distinction is how much of the energy released by the scalar returns to the hidden sector, and when. Here the total decay rate is fixed while the split may vary. The [next calculation](handoff.md) lets the total rate change too.

## A decay weighted by expansion

Use the [oscillating scalar model](../HDBLAST_DISCHARGE_20261215/delayed.md). Let $\sigma=m_\phi(\tau-\tau_e)$ in natural units, $d=\Gamma/m_\phi>0$, $x=a/a_e$, $Z'=-U$, $E=Z^2+U^2$ and $y=H_{\rm phys}/m_\phi$. Time zero is the first end of sustained acceleration. Both radiation components have $p=\rho/3$ throughout decay. They exchange no energy with each other. Initially the visible component is empty and the hidden contribution to $y^2$ is $W=\beta y_e^2$. Decays into the hidden gas are net neutral. Its old comoving charge stays fixed.

Write $V$ for **all** radiation produced by the scalar, in units of comoving energy corresponding to $x^4y^2$. The scalar and expansion obey

$$
 U'=Z-(3y+d)U,\qquad x'=xy,\qquad
 V'=2d x^4 U^2,\qquad y^2=E+(V+W)/x^4 .
$$

They are independent of how the radiation is divided. An instantaneous fraction $0\le b(\sigma)\le1$ returning to the hidden gas corresponds to the final fraction

$$
 dP_d=\frac{2d x^4 U^2}{V_\infty}d\sigma,\qquad
 b_{\rm eff}=\int b\,dP_d.
$$

This normalized measure weights the field velocity and the redshift of the released energy. Simply averaging over time can miss both. Let $B_\nu=\frac47(10.75)(10.75/106.75)^{1/3}=2.857924$ under the assumed change of visible degrees of freedom. For $b_{\rm eff}<1$,

$$
 \Delta_0=B_\nu W/V_\infty,\qquad
 \boxed{\Delta N_{\rm eff}=\frac{\Delta_0+B_\nu b_{\rm eff}}{1-b_{\rm eff}}}.
$$

This is energy bookkeeping under specified thermal assumptions. With subsequent visible entropy conserved, the inferred present curvature magnitude at fixed length increases by $(1-b_{\rm eff})^{-1/2}$ relative to the visible-only history. The log of the comoving reference harmonic changes by $\ln(1-b_{\rm eff})/4$. Finding its crossing time requires the earlier expansion history.

For a trial ceiling $D\ge\Delta_0$, the necessary and sufficient condition is

$$
 b_{\rm eff}\le \frac{D-\Delta_0}{B_\nu+D}.
$$

When $\Delta_0>D$ no split at this fixed total rate can succeed. For a later pure redistribution of energy between the two radiation components the same test applies to the **net** change divided by $V_\infty$ if both components stay conformal. Transport that changes the equation of state, entropy history or decay itself needs separate treatment.

## What survives as the total rate tends to zero?

Fix the initial data with $3y_e<2$, $Z_e,U_e>0$ and $W>0$. The [oscillation bounds](../HDBLAST_DISCHARGE_20261215/delayed.md) and [small-width limit](../HDBLAST_DISCHARGE_20261215/limit.md) give, uniformly for sufficiently small $d$,

$$
 x^3e^{d\sigma}E\le c_+,\quad x^{3/2}\le1+B_s\sigma,\quad
 d^{2/3} V_\infty\to J_0^{4/3}M_\infty>0 .
$$

Thus for some constant $C$ independent of $d$,

$$
 \frac{dP_d}{d\sigma}\le C d^{5/3}(1+\sigma)^{2/3} e^{-d\sigma}.
$$

Every finite time interval gets vanishing weight. For any fixed bounded profile with $b(\sigma)\to b_\infty<1$, split the integral at a late finite time beyond which $|b-b_\infty|$ is arbitrarily small. It follows that

$$
 b_{\rm eff}\to b_\infty,\qquad
 \boxed{\Delta N_{\rm eff}\to B_\nu b_\infty/(1-b_\infty)} .
$$

For instance, a persistent 1% share gives a limiting 0.02887 extra units. Even an arbitrarily small positive decay rate cannot drive that floor to zero. For a constant share, 3.38075% is the limiting threshold at $D=0.10$, approached only as the old radiation becomes negligible. A positive pre-existing bath tightens the finite-rate bound.

Two refinements distinguish short transients from changes on a decay timescale.

* If $|b-b_\infty|\le C_1(1+\sigma)^{-p}$ with $p>0$, the correction in $b_{\rm eff}$ is $O(d^p)$ for $p<5/3$, $O(d^{5/3}\log(1/d))$ for equality and $O(d^{5/3})$ for $p>5/3$. Split at $\sigma=1/d$ and integrate the density bound. A short transient falls away faster than the $d^{2/3}$ contribution from pre-existing radiation. These are upper estimates and require uniform control of the profile.
* If instead $b_d(\sigma)=f(d\sigma)$ for bounded continuous $f$ taking values in $[0,1]$, then

$$
 \lim_{d\to0^+} b_{\rm eff}=
 \frac{1}{M_\infty}\int_0^\infty f(u)\,\xi(u)e^{-u}\,du .
$$

Indeed the cumulative probabilities $V(u/d)/V_\infty$ converge pointwise to $\eta(u)/M_\infty$ by the earlier limit, where $\eta'=\xi e^{-u}$ and $\eta(\infty)=M_\infty$. This continuous distribution yields weak convergence, including for a switch at a single fixed $u$. For example, a channel closing after one decay time retains a positive weight even as $d$ vanishes. No rapid-oscillation replacement is required. This mathematical limit assumes the same matter content indefinitely.

## Forty strong-drag histories at $d=0.01$

The [source table](../HDBLAST_DISCHARGE_20261215/delayed.csv) contains 45 histories at three rates. Five pulse choices at prior drag 0.30, each with eight initial charge parameters, give these 40 examples. Varying charge also changes the coupling scale. Counts describe this grid only.

| Constant hidden share of scalar decay | Extra neutrino units | At or below 0.10 |
|---:|---:|---:|
| 0 | 0.08029–0.08883 | 40 |
| 0.10% | 0.08323–0.09178 | 40 |
| 0.30% | 0.08913–0.09770 | 40 |
| 0.50% | 0.09505–0.10364 | 16 |
| 1.00% | 0.10997–0.11860 | 0 |

Each history allows at most 0.37747% to 0.66641%. The smallest of these limits applies if **every** history must pass. In [constant.csv](constant.csv), max_010 and max_020 are fractions, blank for an impossible target. The suffixes 001, 003, 005 and 010 denote parts per thousand.

For a transient directing all initial heat into the hidden sector the outcomes depend on how long it lasts.

| Prescription for $b$ | Extra neutrino units | At or below 0.10 |
|---|---:|---:|
| $e^{-\sigma}$ | 0.08513–0.09370 | 40 |
| $e^{-\sigma/3}$ | 0.09668–0.10535 | 11 |
| $e^{-\sigma/10}$ | 0.15561–0.16466 | 0 |
| Until first $Z=0$ | 0.08957–0.09818 | 40 |
| Until first $U=0$ | 0.09467–0.10334 | 18 |

For an abrupt fall from one to zero at time $s$, the permitted last time is the quantile $V(s)/V_\infty=(0.10-\Delta_0)/(B_\nu+0.10)$. It ranges from 1.8232 to 4.2574 in $\sigma$. [weights.csv](weights.csv) records this as **latest**, the first zero times, and the effective fractions and excesses for the five prescriptions. The numerical implementation uses the earlier stored final gain and excess for the quantile and independently recomputes the gain.

Holding $d$ fixed requires an immediate change from the incoming interaction. For example, preserving its strength until $Z=0$ [reverses the apparent success of that choice](handoff.md).
