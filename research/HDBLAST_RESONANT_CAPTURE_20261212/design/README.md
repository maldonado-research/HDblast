# Fitting the coupling to two ideal trajectories

For a pulse of signed amplitude $j$ and a shell field moving at speed $u=\dot\phi$, the mismatch channel takes power density $(j-bu)^2$. We first ask what the field and shell would do if this term vanished during the pulse. We then look for one finite coupling function $b(\phi)$ that approximates that behavior in both preparations. The joint fit gives a gain of **95.31** and a scale of **68.57**. Rounding to integers recovers the **95** and **69** used in the live tests.

This is a calibration check. The original pilot used an approximate history, explored the small-displacement regularization and chose rounded parameters. Here we recompute the ideal paths with gravity, expansion or contraction, and scalar friction included. Both preparations inform the design. Neither is a blind validation case.

## Motion under perfect matching

With $bu=j$, write $K=u^2/2$ and take the ascending branch $u=\sqrt{2K}$. On the receiver clock the matching equations during illumination become

$$
\dot\phi=u,\qquad
\dot K=j^2-2(\gamma+3H)K-V'(\phi)u,\qquad
\dot r=2\gamma K-4Hr .
$$

Use $\gamma=1$, $e=K+V+r$ and the same donor, clock ratio $g$, potential and shell acceleration as in the [live model](../live/). The delivered energy per unit solid angle is $W=\int a^3j^2\,d\tau$. The field speed starts at zero and remains positive through the pulse in both ideal solutions. At last light the potential accounts for 85.0164% of the local material energy in the center case and 85.0144% in the offset case. The damping channel is active throughout. Perfect matching removes only the mismatch channel.

## Why the small-displacement power appears

Let $t$ be receiver time from first light. Both oscillator preparations start at zero mode velocity, so $j=Jt+O(t^2)$ with $J>0$. At leading order $K$ grows as $J^2t^3/3$, giving

$$
u\sim \sqrt{2/3}\,Jt^{3/2},\qquad
\phi\sim (2/5)\sqrt{2/3}\,Jt^{5/2},\qquad
b_{\rm ideal}=\frac{j}{u}\sim\sqrt{\frac{3}{2}}\,t^{-1/2}.
$$

Thus the matched coupling grows as $\phi^{-1/5}$ toward first light. At $X=10^6\phi$, the leading coefficients multiplying $X^{-1/5}$ are about 126.85 and 137.86. A finite coupling cannot reproduce the divergent ideal limit. We regularize it at $h=0.1$ and introduce a decreasing factor to suppress the coupling as the pulse fades,

$$
b=B f_L(X),\qquad f_L(X)=\frac{(X^2+h^2)^{-0.1}}{1+(X/L)^2}.
$$

The exponent follows from the onset calculation. The core, the denominator and this two-parameter family are modeling choices. A microscopic origin for the coupling is still needed.

## Comparing four choices

Each entry reports the fraction of received energy that the mismatch formula would assign on a **fixed ideal trajectory**. The mean weights each preparation equally. Actual trajectories change when the coupling is finite.

| How the parameters were chosen | Gain $B$ | Scale $L$ | Center | Offset | Mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| Center only | 97.921 | 64.279 | 0.1561% | 0.6740% | 0.4151% |
| Offset only | 93.053 | 72.896 | 0.5099% | 0.3037% | 0.4068% |
| Joint fit | 95.311 | 68.569 | 0.2487% | 0.3922% | 0.3204% |
| Selected integers | 95 | 69 | 0.2668% | 0.3758% | 0.3213% |

For comparison, the [independent coupled evolution](../independent/) with the selected integers gives 0.2925% and 0.4100% at the pulse tail. The difference measures how the response of the field and shell changes the matching estimate. These fractions refer to the model's radiation channel. They do not measure reflected power escaping into the surrounding bulk.

## Reproducible fitting procedure

For each preparation $i$, define $d\nu_i=a_i^3 d\tau_i/W_i$. With $h$ fixed, minimize the sum of $\int(j_i-Bu_i f_L)^2\,d\nu_i$ over the chosen preparations. At each trial $L$ the linear gain has the exact least-squares solution

$$
B(L)=\frac{\sum_i\int j_i u_i f_L\,d\nu_i}{\sum_i\int (u_i f_L)^2\,d\nu_i}.
$$

This avoids dividing by a vanishing initial speed. The solver samples the derivative of the reduced objective at 161 evenly spaced values of $\log L$ for $0.1\le L\le10^4$, refines negative-to-positive changes by root finding and compares the candidates with both endpoints. This search supplies numerical fits within the chosen family. It does not prove that every local minimum was found.

The integration variable is $z=\sqrt{s/s_{\rm end}}$ for emitter proper time $s$. The code checks the gravitational constraint, donor mass, energy balance including pressure work and the independent quadrature of delivered energy. It halves the maximum step and increases the Gauss–Legendre quadrature from 192 to 384 nodes. The fitted gains, scales and mean mismatches change by less than $10^{-10}$ when scaled by the larger of one and their absolute refined values.

From this directory, run `python -I -B check.py --research ../.. --output /tmp/resonant-design.json`. [Fitting code](check.py) · [Numerical records](results.json)
