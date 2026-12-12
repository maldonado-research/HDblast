# When a current takes time to respond

**Changing the response time alone changed whether the field climbed over the barrier.** At the same steady conductivity of 320,000, both pulses crossed the crest with the shortest response time, both reversed after the comparison cut with the middle one and both reversed before the cut with the longest one. This is an exploratory follow-up to the instantaneous current study. The six parameter pairs were chosen after examining those earlier runs.

Of the 12 new cases, eight reached the cut before reversal. Four had enough energy in the dissipated reservoir at the cut to meet the comparison target. Two reached the crest. **None did both.** This is a small grid. It gives no exclusion for other response times or conductivities. The model assumes something can carry a current from the outset and does not demonstrate the formation of the first particles.

## What changed

Keep the [primary setup](model.md) with a single growing-helicity harmonic $n=3$, two real quadratures, a classical wave seed of density $10^{-60}$, and $K=1000$ to set the coupling $B$. Use the same two sources and evolve the return signal, rolling field and geometry together. Replace the instantaneous current $\nu Y$ by a linear relaxation law. Primes denote conformal time, $A=au$ and $\tau$ is a constant **conformal** relaxation time in this note.

$$
X'=nY,\quad Y'=(BA-n)X-J,\quad \tau J'+J=\nu Y,\qquad
q=\tau\nu,\quad P=\sqrt{\tau/\nu}\,J .
$$

The current starts at zero. It has the same transverse basis as $Y$, preserving zero divergence. The coefficients do not depend on a temperature or a carrier density. This is a trial law, with no inferred microscopic conductivity.

The [driven shell energy calculation](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/drive/MODEL.md) motivates separating stored energy from dissipation. For this current define

$$
E=\frac{|X|^2+|Y|^2}{2},\quad U=\frac{|P|^2}{2},\quad
D'=\frac{|P|^2}{\tau},\quad D_i=0 .
$$

Then $E'=BA X\cdot Y-J\cdot Y$ and $U'=J\cdot Y-D'$. The stored current can release energy back to the wave. Only $D$ grows monotonically. The density is $r=(E+U+D)/a^4$, with the same assumed pressure $r/3$ throughout. This pressure is a model choice, including for the energy in the current. The combination obeys

$$
(E+U+D)'=BA X\cdot Y,\quad
\dot r+4Hr=uG,\qquad G=B X\cdot Y/a^4 .
$$

The scalar acceleration contains $-G$, so the transfer is charged once. The incident and reflected waves still supply just $j^2-(j-bu)^2$. The current does not receive a second source. There is no switch to a plasma or injection of radiation at the cut. Dissipation alone does not establish equilibrium, a temperature, or visible particles.

## Why memory can change a climb

For fixed $A$ with $BA>n$, trial solutions proportional to $e^{s\eta}$ give

$$
s^2+\frac{\nu s}{1+\tau s}=n(BA-n).
$$

For $s>0$ the left side increases in $s$ and decreases in $\tau$. Thus there is one positive exponent and it increases with response time at fixed $\nu$. The current lags a growing wave, reducing the effective damping. A stronger wave can then slow the scalar. This is a frozen-drive check. A moving field can change the driving term, so its trajectory still needs to be evolved.

For prescribed smooth $Y$, the exact current is

$$
J(\eta)=J_i e^{-\eta/\tau}
+\frac{\nu}{\tau}\int_0^\eta e^{-(\eta-z)/\tau}Y(z)\,dz .
$$

At fixed $\eta>0$, $J\to\nu Y$ as $\tau\to0^+$, $U\to0$ and $D'\to\nu |Y|^2$. There can be a short initial transient if $J_i\ne\nu Y_i$. The growing root tends to $(\sqrt{\nu^2+4n(BA-n)}-\nu)/2$. For $A=0.6$, $\nu=320000$, the instantaneous root is 26,982.46. At $q=10^{-7}$ its relative change is below $2\times10^{-8}$. The roots at $q=0.1,1,5$ are 27,178.22, 29,038.40 and 39,431.23. This verifies a rate limit and does not claim uniform convergence of every coupled launch.

## Outcomes on the finer grid

The target is $10^{-4}$ of the corresponding 16,384-step cold cut kinetic density, about $8.00\times10^{-8}$ or $7.55\times10^{-8}$. The ratio uses only $D/a^4$ at the cut, excluding energy still in the wave or current. A dash means the field reversed before the cut. The event times are measured from first contact.

| $\nu$ | $q$ | Ratio, pulse 0 | Ratio, pulse 1 | First event for both | Time, pulse 0 | Time, pulse 1 |
|---:|---:|---:|---:|---|---:|---:|
| 290,000 | 0.1 | 5.465 | 7.513 | Reversal after cut | 0.01401474 | 0.01409847 |
| 290,000 | 1 | 5,615 | 6,609 | Reversal after cut | 0.01174339 | 0.01178617 |
| 290,000 | 5 | — | — | Reversal during arrival | 0.00680796 | 0.00681426 |
| 320,000 | 0.1 | 0.001014 | 0.001352 | Crest after cut | 0.01612533 | 0.01639701 |
| 320,000 | 1 | 0.348 | 0.455 | Reversal after cut | 0.01563556 | 0.01578442 |
| 320,000 | 5 | — | — | Reversal during arrival | 0.00822134 | 0.00824006 |

All shells were contracting when stopped. A crest is not evidence of a later turn. A first reversal leaves later climbs open.

## Checks and reproduction

[response.py](response.py) uses the prior launch calculation with one added current update in a temporary directory. The shortest response times are smaller than a launch step. At each predictor and corrector evaluation we integrate $\tau P'+P=\sqrt q\,Y$ against the interpolating polynomial through the proposed electric amplitude and up to three preceding values. For a conformal step ratio $h=\Delta\eta/\tau$ and a monomial $x^j$ on the unit interval the weight is $h\,{}_1F_1(1;j+2;-h)/(j+1)$. This treats the linear relaxation exactly for the assumed polynomial. All other variables use the inherited launch integrator. After the cut the unchanged event routine integrates the full equations with DOP853.

The independent quadrature comparison for cubic inputs gave error below $1.2\times10^{-14}$. An exact growing solution, including the integral of dissipation, tested both the original instantaneous rate and the three finite-memory rates at the frozen drive. The largest component error divided by the larger of one and the component's exact magnitude was below $3.2\times10^{-13}$. These are checks of the rate functions and convolution, separate from convergence of the complete simulation.

Both 4,096 and 8,192 launch steps gave the same classifications. Across the two grids the largest event-time difference was below $1.61\times10^{-8}$ and the maximum relative change in the dissipated density at the cut or stopping event was below $2.63\times10^{-5}$. The largest absolute ledger residual across both grids was below $5.02\times10^{-6}$ in the inherited units. The largest fine-grid wave-work residual was below $7.55\times10^{-9}$. These checks do not enclose the continuum solution.

[response.json](response.json) holds the test outputs and all 24 histories summarized at their endpoints. In each entry, “stop” is the comparison cut or the earlier reversal. “end” is the first reversal or crest. The three entries in “spectrum” are $E/a^4,U/a^4,D/a^4$ in that order. A false “cut_target” for an early reversal means there is no cut measurement.

Run the first command to check the stored summaries and analytic controls. The second repeats all 24 runs with at most two workers.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B response.py
OPENBLAS_NUM_THREADS=1 python -I -B response.py all
~~~
