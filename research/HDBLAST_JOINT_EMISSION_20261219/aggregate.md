# An integrated budget for a candidate source

[Study](README.md) · [Local angular bound](cone.md) · [Calculation](aggregate.py)

A local requirement on entropy per energy might hold only while the power is small. One can instead test a budget for an entire preparation interval. The following calculation **imports the radial requirements as design targets**. An oblique transport model would have to derive its own requirements.

Use the [previous example](../HDBLAST_SOURCE_PRESSURE_20261219/channels.md). Between first return and the time of peak pressure deficit, request all three of the following conditions per emitter area in dimensionless units.

* The elapsed source time is at most $v_F\simeq0.145090593$.
* The energy radiated is $q=\int J\,du\le q_F\simeq0.024014565$.
* The internal store reaches $V\ge V_{\min}\simeq0.03957850769/2$ from zero.

Each current in physical units is multiplied by $8\pi G_5R^2/6$ and proper time is divided by $R$. Thus time-integrated currents have the same normalization $8\pi G_5 R/6$ as the surface energy density.

The first two ceilings follow for the radial model from its uninterrupted reference at opening. The last is the [minimum pressure deficit](../HDBLAST_SOURCE_PRESSURE_20261219/material.md) converted into a storage requirement. Assume the [two-component source](modes.md), passive ports, no extra channels and aggregate normal momentum shortfall at most 1% of the total emitted energy. In particular $T\le T_*$ and $\int Tj_{\rm loc}\,du\ge q+V_{\min}$ by local entropy balance. The weights in the temperature integral use the actual varying material temperature.

Set $C_0=1+V_{\min}/q_F\simeq1.82405215$. Use the [dual filter inequality](cone.md) at $C_0$ on **each** time slice, keeping the signed entropy and momentum terms. If $M_D$ denotes the instantaneous deficit in the normal momentum current, then
$$
 F(C_0) J_{\rm all}(T)\ \ge\
 J+\beta(Tj_{\rm loc}-C_0J)+\lambda(0.01J-M_D).
$$
This uses $s_{\rm loc}\le\tau s(n)$ and $\beta\ge0$. Individual slices need not pass either constraint. Integration in time gives
$$
 F(C_0)\int J_{\rm all}(T)\,du\ \ge\
 q+\beta\,[V_{\min}-(C_0-1)q]\ \ge\ q_F .
$$
The momentum term is nonnegative after integration. The last inequality follows because $\beta(C_0-1)>1$, so the minimum over $q\le q_F$ occurs at the largest loss. The numerical multipliers are $\beta\simeq6.5243972$ and $\lambda\simeq148.63480$, with normal cutoff $x_0\simeq2.1155937$ and $F(C_0)\simeq0.00013942776$.

For the continuum with $X=RT_*$ and $\epsilon=N G_5 T_*^3$, $J_{\rm all}(T)\le J_{\rm all}(T_*)\simeq1.5706688\,f_*\,\epsilon X^2$ in dimensionless current units. Thus this budget requires approximately
$$
 \epsilon X^2 \ \ge\ \frac{q_F}{1.5706688\,f_*\,v_F F(C_0)}\ \simeq\ 4237.1 .
$$
Reproduce with **python3 -IB aggregate.py** and the dependencies of [cone.py](cone.py). The uninterrupted loss follows by solving $\Sigma'=-\Sigma(g-8\Sigma)$ over $v_F$, with $\Sigma_*$ the smaller root of $\Sigma_*(g-8\Sigma_*)=f_*$. The calculation uses the same quadrature as the local test, now with $x_0<3$.

This is a relaxed necessary test. It discards cooling and the detailed schedule. The numerical inputs and quadrature have no certified error enclosures. Neither meeting this bound nor satisfying the instantaneous force tolerance establishes a matching solution in the radiating geometry.
