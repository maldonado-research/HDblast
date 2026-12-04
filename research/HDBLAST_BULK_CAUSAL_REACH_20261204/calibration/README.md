# How far can a signal leaving the shell travel through a static bulk?

If release begins only at pointlike sites at or after radius 120, on the shell or deeper inside it, at least **166,346 distinct starting sites** are necessary to convert half the shell by causal propagation. Signals may travel through the bulk. This result uses a static five-dimensional Schwarzschild–anti-de Sitter bulk with the measured positive mass and a common shell radius. The proof allows arbitrary causal paths in that geometry. It compares them with a shell retaining the least vacuum energy allowed before a specified coverage fraction.

Some actual bulk rays in the model do beat light confined to the shell. In 20 tests up to the time half of a homogeneous reservoir was released, the fastest rays gained between **0.00119% and 0.05461% in angular distance**. They passed on the inner side of the expanding surface. A signal restricted to the outer side has a tighter bound when the shell energy decreases. [Endpoint records](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Previous shell-only limit](../../HDBLAST_PLATEAU_ENERGY_RELEASE_20261204/survival/)

## A limit that applies to every causal route

The static metric has lapse $f(r)=1+r^2-\mu/r^2$, time $T$, radius $r$ and unit three-sphere angular line element $d\Omega_3^2$. Lengths are in units of the AdS curvature radius. Any future causal path in the static region satisfies

$$
 dT\ \ge\ \sqrt{dr^2/f^2+(r^2/f)\,d\Omega_3^2}.
$$

For a nonnegative number $E$ with $E^2\ge f/r^2$, define $P_E(r)=\sqrt{E^2-f/r^2}/f$. Write $d\ell_\Omega$ for the unsigned angular distance traversed by the path. Cauchy–Schwarz bounds a linear form with optical norm $E$,

$$
 d\ell_\Omega+P_E(r)\,dr\ \le\ E\,dT .
$$

This bound also holds when $dr$ changes sign. Upon integration its radial term depends only on the endpoints. It bounds the full angular path length and hence the geodesic separation of the two angular positions. A future outward null ray in a great-circle plane saturates the inequality when its conserved energy per unit angular momentum is $E$.

Let $e$ be the total non-tension shell density, $a$ its radius, and $H=d\ln(a)/d\tau$ in shell proper time. The normalized constraint gives

$$
 H^2=(1+e)^2-f(a)/a^2,\qquad
 \frac{dT}{da}=\frac{1+e}{f(a) H}.
$$

On the initially expanding branch before first conversion of a fraction $q$, untouched volume retains $V_0$, so $e\ge w=(1-q)V_0$. This requires nonnegative additional averaged energy. Put $E=1+w$ and $H_w(r)=\sqrt{E^2-f(r)/r^2}$. Since $z/\sqrt{z^2-f/a^2}$ decreases in $z$ for $f>0$, the elapsed time satisfies $dT/da\le E/[f(a)H_w(a)]$. Here $H_w(a)>0$ throughout the interval and keeps an initially expanding shell on that branch.

A signal emitted at shell radius $a_i$ from radius $r_i\le a_i$ and arriving later on the shell at $a_f$ now obeys

$$
 \Delta\ell_\Omega
 \le E\!\int_{a_i}^{a_f}\frac{E\,dr}{fH_w}
       -\int_{r_i}^{a_f}\frac{H_w}{f}\,dr
 =\int_{a_i}^{a_f}\frac{dr}{r^2H_w(r)}
       -\int_{r_i}^{a_i}\frac{H_w}{f}\,dr .
$$

For a point on the shell, the radial penalty is zero. Extending the first integral down to the earliest launch radius $a_0$ and up to infinity gives a universal angle ceiling. A point farther inside loses available travel. The ceiling for shell origins agrees with the shell-confined light horizon of a constant-density comparison shell, whose intrinsic photon is also a null geodesic of this bulk. Actual shell energy need only obey the lower bound.

For these numerical endpoints and $q\le 1/2$, $r\ge10$ ensures both $f>0$ and $H_w>0$. Integrating to infinity with the smallest allowed $w$ gives at most 0.02605 static time from radius 120. Reaching radius 120 from 10 takes at least $\arctan(120)-\arctan(10)>0.09133$ in static time because $dr/f\ge dr/(1+r^2)$ for an outgoing path. Thus no arrival can involve visiting or starting at radius 10 or below during this interval. A causal curve with a delayed emission or any radial reversals is covered by the same inequality whenever $r_i\le a_i$. Launches already outside the shell, earlier disturbances and a changing bulk geometry require their own bounds.

The fraction of the whole three-sphere in one angular ball of radius $\chi$ is $[\chi-\sin(2\chi)/2]/\pi$. At the intermediate crossing $q=0.3923$, the upper angle across the four endpoints is at most 0.02231674 radians. The comoving volume fraction is less than $2.35835\times10^{-6}$. Retaining full precision gives a required count of at least 166,346 for each endpoint before half conversion. This is an optimistic volume sum allowing zero overlaps. The earlier shell-only bound rounds to the same integer. [Full data](results.json)

## Which side of the shell gives a shortcut?

When $e(a)$ decreases with expansion, define the variable $E(r)=1+e(r)$ along the shell's swept radii, extending it as its final constant value beyond $a_f$. Consider any signal emitted on the shell which stays outside, $r(T)\ge a(T)$. The local inequality above also holds for this $E(r)$, and $E(r(T))\le E(a(T))$. Its radial action still depends only on the endpoints. Consequently

$$
 \Delta\ell_\Omega\ \le\
 \int E(a(T))\,dT-\int_{a_i}^{a_f}P_{E(r)}(r)\,dr
 =\int_{a_i}^{a_f}\frac{dr}{r^2H(r)} .
$$

The right side is exactly the intrinsic shell photon distance. Equality is reached on the shell. This statement holds for the static region and an expanding shell with nonincreasing energy on the chosen interval. Free causal excursions through either side provide a useful upper envelope when a specific model retains only one side.

We used the four measured starts and the five positive homogeneous release rates of the [previous transfer calculation](../../HDBLAST_PLATEAU_ENERGY_RELEASE_20261204/dynamics/). The release leaves $V=V_0\exp[-\Gamma(\tau-\tau_0)]$ and feeds the lost energy into radiation diluting as $a^{-4}$. This is an imposed transfer rate. Its release fraction marks the endpoints for comparing signal travel over real evolving shell trajectories. It is distinct from the spatial coverage of a simulated pulse.

For each such interval we found a conserved energy per angular momentum $E_*$ giving exactly the measured shell elapsed static time for the outward null ray. Applying the constant-$E_*$ inequality then proves its angular travel is maximal even among curves that reverse direction. Since the actual $e$ decreases, the ray's travel time per radial increment initially exceeds the shell's and later falls below it. It arrives at each intermediate radius later than the shell. Its strictly positive angular gain therefore requires access to radii inside the shell. Here are the finest center results through half release.

| $\Gamma/H_0$ | Final radius | Shell-null angle, rad | Fastest two-sided angle, rad | Angular gain |
|---:|---:|---:|---:|---:|
| 0.1 | 43,970.2 | 0.01794299 | 0.01794727 | 0.02382% |
| 0.3 | 902.33 | 0.01625148 | 0.01626035 | 0.05461% |
| 1 | 226.99 | 0.00872254 | 0.00872545 | 0.03331% |
| 3 | 149.87 | 0.00355992 | 0.00356024 | 0.00898% |
| 10 | 128.49 | 0.00115330 | 0.00115331 | 0.00119% |

## Numerical checks

We integrated the energy transfer, radius, bulk clock and intrinsic angular distance in the shell's decay clock. For the ambient ray we first solved the static-time quadrature for $E_*$. Independently, the affine geodesic solver with unit angular momentum uses $r''=r^{-3}-2\mu r^{-5}$, $T'=E_*/f$ and $\theta'=r^{-2}$. It reproduced the target time and angle within $10^{-10}$ relative at each of the 40 endpoints. A radial guard test, off-shell starts, source delays, direct cap quadrature, a pure-AdS embedding invariant and explicit interior-side checks are included. Across two Python and SciPy stacks the largest relative change in any archived floating-point quantity was below $4.2\times10^{-10}$. From this directory use `python -I -B check.py --output /tmp/hdblast-static-rays.json`. [Implementation](check.py)
