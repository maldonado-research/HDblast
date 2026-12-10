# Constant conversion from first absorption and a radiation-dominated expansion interval

Immediately upon arrival, each positive increment of incident energy goes partly into an ordinary radiation fluid, $r$, and partly into a vacuum-like reservoir, $V$. In the receiver frame the same constant proper decay rate $\Gamma$ acts on $V$ from its first formation. With the total absorbed power density $F$ and the *incident* radiation fraction $q$,

$$
\dot V=(1-q)F-\Gamma V,\qquad
\dot r=qF+\Gamma V-4Hr,\qquad p=-V+r/3 .
$$

The wall starts empty. Conversion conserves the total local energy and continues during contraction, at the turning point and during expansion. The coupling, initial source boost, split and decay rate are inputs. This effective interaction does not give a microscopic reason for absorbed photons to become negative-pressure matter. [Conservation and related literature](../literature.md) · [Test of a possible scalar reservoir](../scalar/README.md)

## Two finite pulses

| Quantity | Compact pulse | Calibrated source |
| --- | ---: | ---: |
| Starting receiver radius | 2 | 4.7 |
| Fraction of incident power initially assigned to radiation | 20% | 2% |
| Decay rate per receiver time | 0.05 | 0.012 |
| Radius at first turnaround | 1.84762 | 4.60755 |
| Time from end of emission, as seen by the receiver, to turnaround | 1.62440 | 3.66421 |
| Time from the same point to radiation exceeding stored energy during expansion | 139.148 | 655.639 |
| Later time evaluated numerically | 500 | 1500 |
| Radiation fraction of **local material** there | 99.99987% | 99.88593% |
| Additional radiation-era expansion guaranteed, in e-folds | >8.26 | >15.93 |

The final line follows analytically from the late numerical state under continued evolution with the same matter law. One e-fold multiplies the radius by $\exp(1)$. The two normalized figures for the expansion law use $2r$ because the tuned low-density Friedmann equation in these units has local linear term $2e$. Each row separately follows its original emitted power and gravity. Two receiver integration tolerances reproduce the turning times and expansion. The alternate switch-on-at-tail tests also integrate the radius equation, evolve comoving radiation directly, vary $\Gamma$, and expose cases that fail. [Earlier time and radius conventions](../calibrated/README.md) · [Decay-rate controls](../window/README.md) · [Separate decay calculations](../decay_cross/README.md) · [Numerical records](results.json)

During the initial contracting interval after the tail, source matter keeps accelerating inward. With zero further external flux, total density satisfies $\dot e=-4Hr$ and $0\le r\le e$, so $e\le e_T(a_T/a)^4$ on this interval. Using the measured minimum radii gives a conservative speed estimate from $\dot a^2=a^2e(2+e)+\mu/a^2-1$. This bounds the receiver’s absolute areal speed by 0.667 in the compact case and 0.263 in the calibrated case. The respective donor speeds are already more inward than −3.36 and −0.489. The source continues moving inward faster than the receiver throughout the required contraction. In the static gap at a common radius, outgoing-coordinate speed increases with proper radial velocity. Two ordered shells cannot meet first with the inner one moving more rapidly inward. While the receiver expands and the source falls inward the ordering persists. On every finite interval in this construction the receiver stays outside its positive-mass horizon. In outgoing time $u$, an inward donor satisfies $dR/du\ge -f(R)/2$, so a simple horizon is approached only at infinite $u$. This result requires no solution on the other side of that horizon. [Null-cut method](../moving/README.md)

## Bounds beyond the time integration

Once emission ends, $V$ decays exponentially and $C=a^4r$ obeys $\dot C=\Gamma V a^4\ge0$. On an expanding interval the total material density $e$ is nonincreasing. Choose the measured late cut $*$ in the table. The constraint gives $H\le\bar H=\sqrt{e_*(2+e_*)+\mu/a_*^4}$. The data have $\Gamma>4\bar H$, so $V/r$ decreases by its exact differential equation. The expansion law can be written

$$
\frac{H^2}{2r}=1+\frac{V}{r}+\frac{e^2}{2r}+\frac{\mu}{2C}-\frac{a^2}{2C}.
$$

The three positive corrections are bounded by their values at the late cut (use $e^2/r=e(1+V/r)$). They total less than 0.000002 for the compact example and 0.00115 for the calibrated one. The curvature term stays at most 0.01 up to $a/a_*=\sqrt{0.01\,(2C_*/a_*^2)}$. Therefore $0.99\le H^2/(2r)<1.01$ up to that radius. Since $\dot a\ge\sqrt{0.99\,2C_*}/a$ throughout this interval, it reaches the stated radius in finite model time, without a turnaround. The radius factors exceed 3,879 and 8.35 million respectively. These are lower bounds at these prepared parameters, with the radiation fraction at least its value at the late cut. They do not estimate how much the physical universe has expanded.

A still later maximum radius follows from the same equations. With $S=e a^4$, $\dot S=4HV a^4$ implies $S\le K=C_*+V_*a_*^4\Gamma/(\Gamma-4\bar H)$ during expansion. The Friedmann constraint then brackets the first maximum by

$$
L=\sqrt{2C_*+\mu}\ \le a_{\max}\le\ U=\sqrt{2K+\mu+K^2/L^4}.
$$

The lower bound uses $C\ge C_*$ and positive remaining terms. At $a\ge L$, positivity of $\dot a^2$ requires $a^2\le 2K+\mu+K^2/a^4\le U^2$. Since $V/r\le\alpha=V_*/r_*<1$, the acceleration equation also gives $\ddot a\le-2(1-\alpha)C_*/U^3<0$ throughout the remaining expansion. A maximum must occur in finite time. For the calibrated case it lies between $1.1958\times10^{19}$ and $1.1968\times10^{19}$ under the same normalized evolution. These bounds concern the ideal closed shell with the prescribed decay law and no further influx. No temperature, particle abundance or observational evidence is obtained from the equation of state. [Code and numerical coefficients](check.py)
