# Send the first ray from a common initial slice

[Overview](README.md) · [All static radii](radii.md) · [Free radial motion](motion.md)

The earlier [static-source example](../HDBLAST_STATIC_EMITTER_20261218/source.md) put the first reception event at radius 2. This fixes the start along a light ray. Here the emitter starts to radiate when the receiver is at 2 on the same **spacelike** slice, initially with no light in flight. This choice uses a physical convention for simultaneity, namely the time of the exterior static vacuum geometry before launch. Other initial hypersurfaces can give different yields.

## Vacuum flight

In the initial vacuum annulus use the time $T$ of the static metric and write $f_8(r)=1+r^2-8/r^2$. The emitter begins at radius $e$ and the receiver at $a_0=2$ at $T=0$. Define the outgoing time by
$$
 u=T-\int_2^r\frac{dr'}{f_8(r')}.
$$
The first emitted ray has label $u=d(e)=\int_e^2 dr/f_8(r)$, whereas the receiver starts at $u=0$. Each later outgoing ray also has a constant label in the Vaidya–AdS annulus. The static formula for $T$ is used only in the initial vacuum. It would be incorrect to propagate the leading ray to a fixed target at 2 and then add an independent delay for wall motion.

For the expanding wall write $s=1/2-1/a$, $z=1/a$, $B=9/8$, $Y=a^4R$, $\sigma=B+Yz^4$,
$$
 H=\sqrt{\sigma^2-1-z^2+\mu z^4},\qquad x=\sigma+H.
$$
The two interior copies are identical and the above $\mu$ is the mass parameter **per side**. A fixed wall potential of $1/8$ and the tuned tension give $B$. Before first light $\mu=8$, $Y=0$, so $H=H_0(z)=\sqrt{17/64-z^2+8z^4}$. The receiver clock $du/ds=1/(xH)$ gives the catch-up condition
$$
 \int_{1/a_1}^{1/2}\frac{dz}{H_0(z)[B+H_0(z)]}=d(e).
$$
The left side increases strictly with $a_1$. For $e=1.8$, the gap delay in the outgoing time coordinate is $0.08556416312\ldots$, and
$$
 2.46674813014828680<a_1<2.46674813014828682 .
$$
The purely geometric minimum emission radius for arrival by 6 lies between 1.57202045 and 1.57202046. The stronger requirement of **positive power** for the static layer puts its limiting radius between 1.63577309 and 1.63577310. These thresholds have different origins. At the second threshold a static emitter initially at mass 8 cannot begin to discharge. All static radii above it allow a signal to arrive before radius 4.

## What arrives

After first light the source and receiver events use the same outgoing label $u$. Let $\mathcal P=-d\mu/du\ge0$. The receiver equations for perfect absorption of radial null radiation are
$$
 u'=1/(xH),\qquad \mu'=-\mathcal P u',\qquad Y'=-\mu'/(2x),\qquad
 \eta'=1/H.
$$
Primes here mean $d/ds$, and $\eta$ is receiver conformal time. The clocks in the following table start at first light. The initial state there is $\mu=8,Y=0$. Only the active interval contributes to radiation or mixing. The conformal duration of the pre-arrival leg in the common-slice example is about 0.15009626.

| Fixed radius 1.8, maximum power | First light at 2 | Common gap time launch |
|---|---:|---:|
| First reception radius | 2 | 2.46674813 |
| Active retarded time | 0.38255526 | 0.29484362 |
| Active conformal time | 0.63261823 | 0.47910105 |
| Final mass on each side | 3.94181751 | 4.97857710 |
| Total $Y$ at radius 6 | 1.23353243 | 0.93104480 |
| Visible $Y$ with the example rates | 0.42737532 | 0.26354219 |

Each deposited increment initially occupies a hidden label. For the last row use [the earlier conversion law](../HDBLAST_STATIC_EMITTER_20261218/checks.md), with equal kinematic energy, mixing rate 4, symmetric jump rates 1 and dephasing rate 1 per unit conformal time. The visible amount at the last ray is
$$
 Y_{\rm vis}=\int\frac{1-\exp[-2(\eta_f-\eta)]\cos[4(\eta_f-\eta)]}{2}\,dY .
$$
This linear model assumes independent incoming increments. The last row is evaluated on the schedule maximizing **total** radiation. It is not an optimization of the visible part. A value of 28.31% visible on the common slice is a population ratio. The evolution does not redistribute momentum.

## Reproducibility and precision

[The interval code](bounds.py) pins the preceding [integer arithmetic implementation](../HDBLAST_STATIC_EMITTER_20261218/certificate.py) by SHA-256. For each flight integral it divides the domain into panels. In each panel it integrates the Taylor coefficients through degree $n-1$ at the left endpoint. The order-$n$ divided derivative is evaluated with the input spanning the full panel. Multiplying it by the panel length to power $n+1$ divided by $n+1$ encloses the integrated remainder. The bracket for first light follows from opposite signs at two prescribed radii. Analogous comparisons bracket both cutoffs.

The post-arrival leg uses the [earlier order-nine Taylor enclosure](../HDBLAST_STATIC_EMITTER_20261218/checks.md) on 128 steps, now with an interval-valued starting point and step size. All derivative bounds still apply on the shorter segment. The bounds for total and visible $Y$ are respectively $(0.93104480265,0.93104480266)$ and $(0.26354219250,0.26354219251)$. The power and terminal-fraction estimates for the [all-radii theorem](radii.md) are checked by [limit.py](limit.py). For the limiting case $e=2$, it evolves $D=\sqrt{5-\mu/4}$ and $Y$ directly with
$$
 D'=\frac{D(\sqrt5-D)(4D-2\sqrt5+1/\sqrt5)}{2xH},\qquad
 Y'=4DD'/x.
$$
The remainder boxes use $|D'|<2$ and $|Y'|<8$, since $D\ge\sqrt3$, $L_2<18.1$, $H>.463$ and $x>1.588$. The coincident-radius limit serves as an upper bound on distinct static emitters.

[The independent reference](reference.py) checks the vacuum travel integral by partial fractions and uses Gauss collocation in log radius at 90 working decimal digits. It integrates the complex conversion kernel and independently integrates the emitter clock in $D$. [The moving-layer calculation](coupled.py) instead uses fourth-order Runge–Kutta, the dynamical junctions and population equations. The three approaches agree on the central example to the displayed table precision. The interval bounds concern integration of the stated equations. They leave model error and observational uncertainty unquantified.
