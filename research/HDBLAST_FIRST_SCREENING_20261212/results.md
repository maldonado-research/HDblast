# What changes when the current responds?

The two primary runs start from contact with an entirely magnetic seed. The first positive electric peaks differ by **0.029%** relative to their mean. That agreement is specific to these two related pulses and a shared particle model. Changing the particle mass matters more.

## First peak and first return through zero

| Quantity | Pulse 0 | Pulse 1 |
|---|---:|---:|
| Peak projected field $E/E_0$ | 0.03189882 | 0.03188965 |
| Time of peak $t$ | 0.001488589 | 0.001473301 |
| Time to reach 0.1 with current disabled | 0.001532810 | 0.001517586 |
| Time of zero after peak $t$ | 0.001635120 | 0.001630640 |
| Slope at zero per unit $s$ | −1.3881 × 10⁻⁷ | −1.0878 × 10⁻⁷ |
| Particle energy $D$ at zero | 0.002435922 | 0.002468484 |
| Work spent creating pairs $C_b$ | 1.09634 × 10⁻⁶ | 1.09455 × 10⁻⁶ |
| Work spent accelerating pairs | 0.002434825 | 0.002467389 |
| Longitudinal pressure divided by $D$ | 0.999999792 | 0.999999799 |
| Each transverse pressure divided by $D$ | 1.0935 × 10⁻⁸ | 1.0604 × 10⁻⁸ |

Here $t$ is shell time in units of $L$ from contact and $s$ is the faster particle clock. The controls use the same launches without either charged current. They differ from the earlier passive histories which imposed a drain. The reported zero is for the electric projection after amplification. Magnetic energy remains. Read the [model and units](model.md) before interpreting the pressures.

For pulse 0, the conduction current at the peak is $1.8104\times10^{-6}$ and the creation current is $4.51\times10^{-9}$. Together, with the radius factors, these balance the classical drive and compression. The drive continues to supply work after the peak. By the zero the conduction current has nearly doubled. The cumulative scalar work is 0.002435922, whereas the wave at its peak held only 0.000508743. The energy transferred to particles can therefore exceed that peak wave energy. The signed mass work is about $-3.1\times10^{-15}$ at the zero.

**Conversion to heat remains an open step.** In the two runs, 0.0450% and 0.0443% of the field work on the pairs pays the cost of creating them. The rest goes into acceleration. The [pressure inequality](model.md#a-lower-bound-on-the-pressure-difference) makes this imbalance a test even without fine resolution of the transverse pressure. At the zero the charged density in the shell convention is only about $4.87\times10^{-28}$ or $4.94\times10^{-28}$. Neither the supply of enough energy for cosmology nor its conversion to a thermal plasma follows.

## How the assumptions affect the result

| Change from contact calculation | Pulse 0 peak | Pulse 1 peak |
|---|---:|---:|
| Original split seed, one responding direction | .03189661 | .03188840 |
| Start response at wave density $10^{-37}$ | .03136989 | .03136740 |
| $10^{-35}$ | .03126579 | .03126360 |
| $10^{-33}$ | .03115234 | .03114964 |
| $10^{-31}$ | .03106704 | .03106197 |
| Half the assumed pair source | .03432097 | — |
| Twice the assumed pair source | .02977426 | — |
| Half the trial mass | .00927859 | — |
| 1.5 times the trial mass | .06622781 | — |

Dashes indicate cases not run. The delayed switches change timing substantially. At $10^{-33}$ the pulse 0 peak occurs at $t=.00404568$. These switches test sensitivity to an artificial preparation. All 23 evolving runs with the current active cross zero after the peak. They include resolution tests and share input histories. They are not independent statistical trials.

## A similar peak can hide a different outcome

Hold $a=4.7$ and $u=.156$ fixed, close to the two peak speeds .156175 and .155683. In the resulting equations $x'=cy$, $y'=gx-J-J_b$ with $c=3/(4.7\lambda)$ and $g=(Bu-3/4.7)/\lambda$. We also test an independently chosen $g=.5$. Each fixed calculation uses a magnetic start. The imposed drive changes the time from contact. Compare field values at their respective extrema.

| Control | Peak | First positive minimum |
|---|---:|---:|
| Frozen speed, step 12 | .031897072 | .000109591 |
| Frozen speed, step 6 | .031897068 | .000109586 |
| $g=.5$, step 12 | .028176709 | .000062845 |
| $g=.5$, step 6 | .028176708 | .000062843 |
| $g=.5$, independent integral calculation | .028176707 | .000062843 |

The frozen-speed peak differs from the first evolving result by about 0.006%. Yet the fixed case turns above zero. Treat the sign change as sensitive to the drive and the low-field current. Holding the radius and the speed fixed changes both the earlier history and the instantaneous drive. This comparison cannot isolate either change alone.

* With immediate acceleration and zero birth cost an [oscillator calculation](oscillator.md) puts the frozen-speed peak in $(.031897136,.031897138)$. Its falling trajectory is symmetric in the simplified dynamics.
* With finite acceleration and birth work a [separate proof](peak.md) puts that peak in $(.031896,.0318973)$ and the $g=.5$ peak in $(.028176,.0281768)$. These are bounds on maxima. The positive minima are numerical findings.
* An [independent integral method](validate.md) uses potential as the clock and integrates transverse momentum analytically. For $g=.5$ it agrees with the step-6 field at six comparison potentials to within $2\times10^{-9}$ and with the conduction current to within $3\times10^{-11}$. Its peak potential is about 1186.938 versus 1186.935. This checks the computation in a restricted model. Both methods assume the same local production law.

## Resolution and records

In pulse 0, changing the particle step from 12 to 6 shifts the peak by $3.5\times10^{-9}$ and its potential by about .0031. Step 24 gives .0318988392. Doubling the transverse nodes from six to twelve or lowering the cohort cutoff from $10^{-38}$ to $10^{-65}$ leaves the peak unchanged at ten decimal places. Halving the launch resolution moves each primary peak by less than $1.4\times10^{-10}$. The delayed pulse 0 switch at $10^{-33}$ shifts by less than $5\times10^{-9}$ when changing step 16 to 8. Across all runs the maximum full-step absolute residuals in wave plus particle work, charged energy and the pressure trace are below $3\times10^{-16}$. The junction residual is below $2\times10^{-15}$. Conservation and comparisons at finite resolution cannot bound model error.

The [archive](runs.json) lists column names in labels. Each of the 29 runs stores overrides to the defaults in [run.py](run.py), event rows, threshold times, diagnostics and linearly interpolated samples. The extra first entry of each sample is its offset in $s$ from the peak or final control row. The fixed arrays for the constant cases use potential as abscissa and have no extra column. The diagnostic slope_above_01 refers to fields at least .01. The nodes count is the number of retained cohort and transverse-node combinations. Integrals and currents include both charges, while pairs counts pairs.
