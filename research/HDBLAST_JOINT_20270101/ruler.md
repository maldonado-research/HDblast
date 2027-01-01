# How much later heating could the length checks tolerate?

Two constraints compete. A larger closed universe today hides curvature, but at fixed physical wavelength today it makes the physical momentum of that mode at launch larger. At the assumed length, all the room between these requirements amounts to **0.6604 e-folds in radius**. This explains why a change in acceleration of less than one e-fold can reverse the decision.

We can decide both requirements without integrating a single returning ray **after** a specified opening state. The [late bound](bound.md) applies, including its restrictions on regularity, channels, pressures, residual energy and the emission rate. Keep $d\ge .035$, and allow the emission envelope to double over that late interval.

## Remove the unknown duration

As in the [earlier length calculation](../HDBLAST_COUPLING_20270101/scales.md), identify the whole closed spatial section with the shell, use visible equilibrium radiation at the cut with $g_s=g_\rho=g=106.75$ and take $\ell=\bar M_4 L=4244281.461733577$. This is a fixed example from the [previous state calculation](../HDBLAST_STATE_TEST_20270101/state.csv) at $\tau=.00343$, $X=2$. The new receiver changes the evolution. There is no new perturbation fit here.

Let $D$ be the ratio of visible comoving entropy today to that at the cut. We use $D=1$ for the scan. Larger $D$ models entropy added later at fixed present temperature. The product $R_c r_c^{1/4}=R_a (W_c r_a)^{1/4}$ fixes the present radius in Mpc,

$$
 \mathcal R_0=R_a D^{1/3}
 \left(\frac{180\ell^2 W_c r_a}{\pi^2 g}\right)^{1/4}
 \left(\frac{g}{43/11}\right)^{1/3}
 \frac{\hbar c}{k_B T_0}.
$$

Take $T_0=2.72548$ K, $k_B=8.617333262\times10^{-14}$ GeV/K and $\hbar c=1.973269804\times10^{-16}$ GeV m with $3.0856775814913673\times10^{22}$ m per Mpc. The conversion holds the equilibrium counts and the temperature fixed. It prescribes no later heating mechanism.

Use $D_H=299792.458/70$ Mpc. Assume that a mode with $k_h=.20$ per Mpc already exists at launch $R_i=2$, treating large harmonics as continuous, and impose $M_5^3=\bar M_4^2/L$. The two internal benchmarks are
$$
 K=(D_H/\mathcal R_0)^2<.001,\qquad
 \chi=p_i/M_5=k_h\mathcal R_0/(2\ell^{2/3})<1 .
$$
Thus $D_H/\sqrt{.001}<\mathcal R_0<2\ell^{2/3}/k_h$, approximately 135,432 to 262,142 Mpc. At fixed cut state an entropy factor $D$ scales $K$ by $D^{-2/3}$ and $\chi$ by $D^{1/3}$. The upper endpoint in $D$ for a given passing trajectory is $\chi(1)^{-3}$, approximately 1.12513903 for $d=.035,\gamma=12$. These are conditional consistency tests. Changing the cutoff or introducing the mode after launch changes the question.

## A sufficient interval even with heat returning

By [the two radiation inequalities](bound.md), $W_c>.99022$, $s_c^2<12.9$ and $2r_c\le H_c^2+10^{-52}$. Combine the two end estimates,
$$
 .00826(.99022)<W_c r_a=s_c^4 r_c
 <12.9^2(.0001+10^{-52})/2.
$$
The lower bound is sufficient for curvature and the upper bound for momentum. With radii in units of the bulk length, a simple sufficient test is
$$
 \boxed{4.15\times10^{27}\le R_a D^{1/3}\le 7.99\times10^{27}.}
$$

More specifically, [ruler.py](ruler.py) checks the table by raising all positive comparisons to the twelfth power, using rational arithmetic and the $\pi$ bounds in [bound.py](bound.py). Rows describe rectangles of sufficient conditions. The endpoints in the last column are included.

| Examples in the scan | Assumed $R_a/10^{27}$ | Guaranteed $D$ interval |
|---|---:|---:|
| All seven passing settings | 4.34 to 7.71 | 1 to 1.11 |
| $d=.036,\ \gamma=12$ | 5.25 to 5.26 | 1 to 3.50 |
| $d=.0365,\ \gamma=12$ | 4.34 to 4.35 | 1 to 6.20 |

The [numerical openings](scan.csv) lie in these ranges. The calculation supplies no interval proof that the pulse reaches them. It also cannot protect the result against returns or altered emission **before** opening, changes to $\ell$, additional bulk species outside the emission budget, or loss of regularity. The interval is useful as an independent target for a future bulk evolution. A candidate outside it requires a tighter calculation and need not fail.
