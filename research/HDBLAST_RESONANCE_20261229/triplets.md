# What happens if only the homogeneous mode is squeezed?

[32 comparisons](triplets.csv) · [Reproduce](triplets.py) · [Full phase test](rotation.csv) · [Switched interaction](switching.md)

**The large phase effect survives.** Keep the homogeneous oscillator in its original squeezed state and put every higher oscillator in its vacuum. Across all 32 histories the replacement retains only 0.848% to 2.173% of the mean free excitation energy. Yet it changes the ratio of flipped to original response by less than 0.175%. In this control the resonant vertex alone gives zero odd probability at all times.

The comparison holds the background, conformal window, coupling profile and mode cutoff fixed. It replaces the quantum input after release, without recalculating the geometry. Each mode remains available for excitation by the interaction. The flip $z_1\mapsto-z_1$ preserves the initial count probabilities **within** either preparation. Replacing the higher oscillators with vacuum changes those probabilities.

## Reference results

The response $D$ is the coefficient of $\lambda^2$ in the probability of odd homogeneous count for the switched quartic. The table gives both coefficients in the control and compares their ratio with [the original calculation](rotation.py) using the full prepared field. All rows here use 320 cells and 512 levels.

| History | Energy retained | Control $D(z_1)$ | Control $D(-z_1)$ | Control ratio | Full ratio |
|---|---:|---:|---:|---:|---:|
| A nominal | 0.848% | 0.000507758 | 0.00261313 | 5.14641 | 5.15162 |
| A lower | 2.168% | 0.00175084 | 0.294910 | 168.43949 | 168.44008 |
| A middle | 1.434% | 0.000779583 | 0.199489 | 255.89180 | 255.86699 |
| A upper | 1.402% | 0.000146622 | 0.0728288 | 496.71165 | 495.94260 |
| B nominal | 0.849% | 0.000522820 | 0.00270358 | 5.17116 | 5.17577 |
| B lower | 2.117% | 0.00153843 | 0.267580 | 173.93086 | 173.92997 |
| B middle | 1.371% | 0.000532589 | 0.152038 | 285.46906 | 285.40342 |
| B upper | 1.364% | 0.000130386 | 0.0684679 | 525.11610 | 524.20903 |

For upper B the large ratio owes much to the small original response. The control after the flip gives a coefficient of 0.06847. Neither this coefficient nor the ratio gives a finite-coupling probability.

## Two paths to one odd final state

Use $U=16\pi^2$, $z=z_1$ at the free readout $R=4$ and $\eta\in[-L,0]$ relative to that readout. For $s=1+\eta/L$ define

$$
 J_j=\int_{-L}^0 140s^3(1-s)^3 e^{2ij\eta}\,d\eta
 =L e^{-ijL} F_j,\qquad F_j=105\,j_3(jL)/(jL)^3,
$$

where $j_3$ is the spherical Bessel function. The homogeneous creation amplitude in the squeezed basis is proportional to
$(e^{i\eta}+\bar z e^{-i\eta})/\sqrt{1-|z|^2}$
by the [oscillator convention](../HDBLAST_SURFACE_FIELD_20261228/feedback.md). The sign in the exponential of $J_j$ follows from using the **end** of the pulse as phase origin.

At first order in amplitude the odd projection selects one homogeneous leg and three nonconstant legs. Terms with only two excitations cannot pair a single homogeneous leg with a nonconstant harmonic to form a scalar. The angular integral with three homogeneous legs and one nonconstant harmonic also vanishes. All three higher legs must create particles in this control. Their frequencies $b,c,d\ge2$ satisfy $1+b+c+d=2j$. Creation or annihilation on the homogeneous leg gives the two time factors $J_j$ and $J_{j-1}$. They can reach the same final state from adjacent even homogeneous counts.

For an ordered triple the sum over angular indices of the squared vertex is one if $b+c+d$ is odd and $|b-c|<d<b+c$, and zero otherwise. This follows by coupling two of the [three characters](projector.md) to the third. Let $D_j$ count the allowed ordered triples through level $M$. Then

$$
 D(z)=\frac{2}{3U^2(1-|z|^2)}
 \sum_{j=4}^{\lfloor(3M+1)/2\rfloor}D_j
 \left|J_j+\bar z J_{j-1}\right|^2 .
$$

Four choices of the homogeneous leg in the [ordered vertex](moments.md) and the norm of the three remaining creators give $(4/12)^2 3!=2/3$. The smallest allowed triple is a permutation of $(2,2,3)$. Both paths raise free energy, by at least six units. The pulse supplies the missing frequency. Under the resonant generator every occupied count sector starts at $E=C$ and stays there. It contains only the homogeneous number state, which has even count. Thus this control can respond without any initially occupied higher level or resonant energy transfer.

### Counting and the phase sign

The deficits $j-1-b,j-1-c,j-1-d$ are nonnegative and sum to $j-2$. For $j\le M+1$ the three choices with one deficit equal to $j-2$ violate the lower frequency bound. For $j>M+1$ every deficit must be at least $j-1-M$. Subtracting that minimum from each leaves a sum of $3M+1-2j$. In the displayed summation range,

$$
 D_j=\begin{cases}
 \binom{j}{2}-3 & j\le M+1,\\
 \binom{3M+3-2j}{2} & j>M+1.
 \end{cases}
$$

Since $F_j$ is real, the summand divided by $D_jL^2$ is

$$
 F_j^2+|z|^2 F_{j-1}^2+2 F_j F_{j-1}\operatorname{Re}(z e^{-iL}).
$$

The final factor is the real part of the freely propagated ratio at the midpoint. It is negative in every row, and $\sum D_j F_j F_{j-1}$ is positive. The two paths therefore interfere destructively in the original control and constructively after the flip. The close numerical agreement with the full phase test concerns this specific observable and pulse. It gives no guarantee of closeness of the two field states or their later evolution.

## Numerical checks

Run `python3 -IB triplets.py` using the Python standard library. Add `--write` to regenerate [triplets.csv](triplets.csv). The code reads the [saved phases](../HDBLAST_ACTIVATION_20261228/phase.md), [durations and vacuum results](switching.csv) and [full responses](rotation.csv). It uses the real transform and integer counts from [vacuum_check.py](vacuum_check.py). Direct time integration with 4096 midpoints checks the complex phase at three frequencies per row. The code checks the real interference identity and recovers the vacuum odd coefficient at $z=0$.

Energy retained is $\nu_1/\sum_{n=1}^M n^3\nu_n$ with $\nu_n=|z_n|^2/(1-|z_n|^2)$. Each `change` column is the control divided by the corresponding full value, minus one. Their maximum absolute values across all grids are 1.689% for the original coefficient, 1.587% for the flipped coefficient and 0.175% for their ratio, rounded up.

Grid sensitivity is a separate comparison. Against the reference control for the same source and threshold, using 256 levels changes individual coefficients by up to 5.06% and their ratio by less than 0.394%. With 512 levels, doubling the spatial resolution changes those coefficients by less than 0.028% and halving the time step changes them by less than 0.000004%. These tests concern the specified finite grids.
