# Can a bank of resonators use the first thermal return?

[Study](README.md) · [Earlier rotation](../HDBLAST_RESONATOR_BUDGET_20261227/coherent/README.md) · [Thermal normalization](../HDBLAST_RESONATOR_BUDGET_20261227/switch/cutoff.md) · [Rational checks](bank_bound.py) · [Independent thermal scan](pole_scan.py)

At one particular delay two copies of the thermal input can have a field correlation near 0.637 in magnitude. A resonator samples a range of delays. Here a single pole transmits less than 3.70% of the retained power in the fast branch and less than 3.46% in the slow branch under the earlier constant-power control. Even with arbitrary passive couplings, a stationary bank with disjoint paths, direct power capped at 4.008% of output and at most 200 centers in each direction and class fails a joint power test.

## Assumptions

Freeze the temperature, geometry and controls. Use stationary independent thermal modes and the steady response without a stored transient. All times are source proper times with the anti-de Sitter radius and light speed set to one. The fast and slow classes have energy lifetimes $T=0.00016$ and $0.00032$, respectively. At fixed $q=\sin^3\theta\ge 10^{-8}$ the available angular frequencies are
$$
\omega_n=\frac{\sqrt{n^2-1}}{1.8q^{1/3}},\quad n\ge2,\quad
x_n=\omega_n/\Theta,\quad h=(1.8\Theta q^{1/3})^{-1}.
$$
Take $680000\le\Theta\le1410000$, so $h<0.0005$. Retain the band from 136000 or 680000 to 22560000 and split by the parity of $\lfloor\omega_n/80000\rfloor$ with even band indices assigned to the fast branch. Average in each class at each direction with weights
$$
p_n=\frac{h[F_4(x_n)+h^2 F_2(x_n)]}{Z},\qquad F_k(x)=\frac{x^k}{e^x-1}.
$$
The normalization $Z$ sums the numerator over that retained class including spherical multiplicity through $n^2=1+(x_n/h)^2$. We import the earlier thermal-band estimate $Z>(0.4745-0.25/24)24.88>11.5$. These weights refer to the entire available input. Discarding unwanted modes cannot increase the available power of the remainder.

The maximum of $F_4$ occurs at the positive root $x_*=4(1-e^{-x_*})$. This root exceeds 3.92 because the degree-nine Taylor sum for $e^{3.92}$ exceeds 50 and the right side is strictly concave. Thus $F_4(x_*)=x_*^3(4-x_*)<3.92^3(0.08)$, and $F_2\le2$ from the exponential series. Consequently $p_n<gh$ with $g=5/11.5$. The spacing of $x_n$ is at least $h$.

## A constant rotation and one pole

For detuning $\delta=\omega_n-\Omega$ use $H=(1+2iT\delta)^{-1}$. Define $A=\langle |H|^2\rangle=\mathrm{Re}\langle H\rangle$ in the retained class. The interval $|2T\delta|\le v$ contains at most $1+v/(T\Theta h)$ modes. Its probability is bounded by $gh+gv/(T\Theta)$. Integrating this bound against $2v/(1+v^2)^2$ for $v\ge0$ gives
$$
A\le g\left(h+\frac{\pi}{2T\Theta}\right).
$$
This follows by writing $1/(1+t^2)$ as the integral of that kernel from $t$ to infinity. The estimate holds for every center $\Omega$.

For the earlier control at $m=1$ the two fields before the rotation, per unit incident amplitude, are $1-0.4H$ and $-0.8H$. With $c=11/(5\sqrt5)$ and $d=2/(5\sqrt5)$ the outward field is
$$
-d(1-0.4H)-0.8cH=-d(1+4H).
$$
The direct and resonant terms alone have powers $0.032$ and $0.512A$ relative to the retained input. The interference contributes $0.256A$. Their real normalized field correlation is $\sqrt A$. The returned power fraction is $1-0.032-0.768A$.

Allow a constant phase on the first port before the lossless rotation. The largest transmitted fraction then becomes
$$
0.032+0.59904 A+0.2816|\langle H\rangle-0.4A|
\le 0.032+0.59904 A+0.2816\sqrt{A(1-0.64A)}
$$
by Cauchy–Schwarz applied to the two intermediate fields.

| Energy lifetime | $A$ below | Real correlation before phase change below | Original transmission below | With phase adjustment below |
|---:|---:|---:|---:|---:|
| 0.00016 | 0.00650 | 0.081 | 3.70% | 5.855% |
| 0.00032 | 0.00336 | 0.058 | 3.46% | 5.032% |

These fractions use available input power as denominator. The separate prompt constraint in the next test uses **required output power**.

## Where the short-delay peak went

The scan uses $\Theta=1350000$, both lower cutoffs and two directions. It scans centers from zero through 22560000 with grid steps 100 and 50. It uses linear binning and a padded fast Fourier transform to locate promising centers, then recomputes both complex outputs directly at the selected centers. The best sampled transmissions with the original rotation are about 3.406% and 3.305%. The inequalities above cover centers between samples.

At $q=1.1\times10^{-8}$ and lower cutoff 680000, set $\Omega=5320000$ and $5400000$ for the fast and slow branches. The pole phases approximately align the first return at $\Delta=\pi/80000$. The real part of $\langle e^{-i\delta\Delta}\rangle$ is about 0.637 in both. With $z=1/(2T)+i\delta$, the impulse response is $e^{-zt}/(2T)$ for $t\ge0$. The signed contribution of an interval $[a,b]$ to $A$ is $\mathrm{Re}\langle H(e^{-za}-e^{-zb})\rangle$.

| Branch | Window $\Delta\pm10/\Theta$ | All delays |
|---|---:|---:|
| Fast | 0.001575 | 0.002685 |
| Slow | 0.000836 | 0.001369 |

The return makes a sizable contribution to a small integral. The window is a diagnostic choice and its contribution is not a separate power channel.

## Arbitrary disjoint assignments to 200 centers

At each direction and class allow up to $N$ distinct centers. Each incident carrier may be rejected or routed through one path. Require orthogonal outputs for independent power accounting, no frequency conversion and no cascades. For that path let the transmission be $(1-H)C+HR$, where $C$ and $R$ are its off-resonance and on-resonance transmission amplitudes, both of modulus at most one. This is the form of a constant background plus a single simple pole. Only endpoint contractivity enters the upper bound, so the estimate grants freedom beyond a passive realization.

For incident amplitude $x$, direct amplitude $d_0=Cx$ and $s=|H|^2$, the transmitted amplitude obeys $|y|\le\sqrt{1-s}|d_0|+\sqrt{s}|x|$. Completing the square for $\lambda>1$ gives
$$
|y|^2\le\lambda|d_0|^2+
\frac{|x|^2}{1+(1-1/\lambda)(2T\delta)^2}.
$$
Grant every frequency the nearest of the $N$ centers for the second term. The probability that $2T\sqrt{1-1/\lambda}\,|\delta|\le v$ is bounded by
$$
\min(1,a+bv),\qquad
a=Ng(0.0005),\qquad b=\frac{Ng}{T(680000)\sqrt{1-1/\lambda}} .
$$
This follows by adding the interval counts for all centers. For $N=200$, $a<1$. Integration against the same kernel bounds the thermally averaged coefficient of $|x|^2$ by $a+b\arctan((1-a)/b)$. The rational check uses $\pi<22/7$ and an alternating arctangent series around the angle $\pi/4$.

| Branch | $\lambda_i$ | Upper bound on $b$ | Coefficient below $F_i$ |
|---|---:|---:|---:|
| Fast | 3.35 | 0.9543 | 0.795 |
| Slow | 2.55 | 0.5126 | 0.597 |

Let $X_i$ denote the full available retained power in the class and $D_i$ the direct power alone after routing. Integrating over directions preserves $J/2\le \lambda_i D_i+F_i X_i$ if both branches deliver the target $J/2$. Impose the early cone supply $\sum_i X_i\le1.264J$ and the small prompt cap $\sum_i D_i\le0.04008J$. Then
$$
\frac{\sum_i X_i}{J}\ge
\sum_i\frac1{2F_i}-0.04008\max_i\frac{\lambda_i}{F_i}>1.295 .
$$
The two power requirements are incompatible for this family. A uniform cap must be at least 201. This is a necessary count of distinct permitted center frequencies at fixed direction and class. It does not require every direction to use 201 centers or show that 201 suffice.

These frozen tests leave time-dependent loading, genuinely coupled poles, repeated scattering, additional input ports and the pressure cost of preparing and sorting the radiation open. The tests alone determine neither a launch history nor a thermal plasma.

## The hotter launch slice

For $\Theta\ge1350000$ the same argument is stronger. This includes the gross thermal upper temperature on ages 0.10001 through 0.10801, since $\Sigma>0.191$. It is also a separate conditional test at that temperature for a retained thermal spectrum. Use the actual cone ceiling $1.264J$ as an additional assumption. The constants above give $g=4.82/11.54$ as a valid tighter weight factor and $h<0.000192$. Take $\lambda_1=3.33,\lambda_2=2.53$. For $N=444$ use $b_1=1.026396$ and $b_2=0.552021$ rounded upward. Using the common $a=Ng(0.000192)$ gives
$$
 \sum_i X_i/J>1.2646>1.264 .
$$
So **even 444 centers fail** under these conditions. The [interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#thermal-resonance) varies $N$ from 200 through 600 with $b_i$ proportional to $N$. Its displayed lower bounds round down. For the certificate use $\arctan x=\pi/4+\arctan((x-1)/(x+1))$ with an absolute series remainder bound. Larger values of $b_i$ loosen the integral since the distribution bound increases pointwise. Larger $F_i$ also loosen the final lower bound, which is the minimum of $\sum_i(1/2-\lambda_i D_i/J)/F_i$ over the allowed direct powers with positive numerators. Above the displayed exclusion the test is inconclusive.
