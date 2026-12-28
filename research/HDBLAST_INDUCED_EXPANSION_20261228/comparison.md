# How the receiver affects the expansion history

[Measured quantities](pairs.csv) · [Mean and derivative checks](defects.csv) · [Covariance derivation](response.md) · [Joint readout](design.md)

## Experiment and units

Use the [prepared emitter and two moving gravitational junctions](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md), the [surface action](../HDBLAST_SURFACE_FIELD_20261228/action.md) and the [quantum model](../HDBLAST_SURFACE_FIELD_20261228/feedback.md). The pulses have equal initial energy budgets. A and B have different source stiffness and initial orientation, respectively $(0,3.16\times10^{-9})$ and $(200,10^{-12})$. This comparison cannot isolate stiffness alone. The bulk scalar has angular sectors 7 and 5. The receiver carries tension $9/8$, trace coefficient $Z=0.05$ and mass parameter $\mu=8$. Its initial radius is 2 and the initial gap mass is 8. The trace starts at zero. For threshold factor $r$ set

$$
 \phi_c=0.0055r,\quad F=[|\Phi|^2/\phi_c^2-1]_+^3,\quad V=R^2 F,\quad \xi=10^{-4}.
$$

One real conformal field starts in the vacuum. Use 512 complete levels and 320 radial cells unless stated. The reference has $r=1$. The shell reacts to bulk normal stress and flux, classical wave storage and reflection, expansion work, quantum energy and pressure, and the changing force on the trace. No imposed thermal conversion fraction enters. $R$ is the receiving radius and $k=\dot R/R$ in its proper time.

## Which noise is shared?

For means $a,b$ and gradients $g_A,g_B$ of the same output, use $s_i=\|g_i\|/\sqrt 2$ and $s=\sqrt{s_A^2+s_B^2}$ for two independently prepared systems. The reported ratio is $|a-b|/s$. This is a scale comparison. It is neither the uncertainty of a fitted parameter nor the likelihood of obtaining one observed history. A symmetrized covariance does not supply a measurement distribution.

* At 3.75 the mean rates are 0.478442397 and 0.478462804. Their single-history widths are 0.00003496 and 0.00003400. The difference has width 0.00004876.
* Reusing the same quadratures in A and B gives an effective correlation of 0.999803, width 0.000001180 and ratio 17.30 for that **same single-radius difference**. This is a diagnostic of input pairing. It is inappropriate for two independent systems.
* If B uses a separately rotated version of A's two quadratures at each level, the smallest and largest possible widths are the norms of the level-by-level differences and sums of the two gradient lengths, divided by $\sqrt2$. Aligning or opposing each pair attains the respective limit. At 3.75 the interval is about $[1.04\times10^{-6},6.90\times10^{-5}]$. Such independent rotations allow more freedom than a single clock shift.
* With $K$ independent fields sharing the total weight equally on each shell, the conditional ratios grow by $\sqrt K$. This holds only at fixed mean dynamics and with the indicated noise source alone.

The [DMDE paired comparisons](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/README.md#L24-L39) motivated the pairing control. [HRF timing ambiguity](https://github.com/maldonado-research/black-holes-hrf/blob/5c10debdc1c18c67eb70d5489cccaa7fec16b810/research/exterior/DELAY.md#L5-L26) motivated checking relative phases. These are methodological analogies. No physical parameters or evidence were transferred.

## What the intermediate radius misses

At fixed $R=3.75$ the gravitational junction gives
$$
 m=R^4[k^2-(9/8+\rho)^2+1+R^{-2}] .
$$
Here $\rho$ includes the trace and quantum field, excluding tension. The positive rate-density correlations (0.828 for A and 0.868 for B) partly cancel in this difference. The mass is a derived quantity. Reusing all three as independent inputs would count information twice. If rate and density have independent fractional RMS errors $\alpha$ at fixed radius, with known tension, the added mass-difference width is $128.04\alpha$ to first order. Adding this in quadrature reduces the ratio from 5.41 to 2.39 at 100 parts per million, and to one near 262 parts per million.

The difference $k_A-k_B$ is positive at 3.5 and negative at 4. Assuming continuity, there is an intermediate crossing. Motivated by the sampled values, define
$$
 P=100(k_4/k_{3.5}-1),\quad
 g_P=\frac{100}{k_{3.5}}[g_4-(k_4/k_{3.5})g_{3.5}].
$$
Here $P$ denotes percent change, distinct from the normal stress in the junction equations. The mean changes are −0.335715% and −0.270862%. Within each history the endpoint correlations are 0.92474 and 0.92373. They give a combined width of 0.003709 percentage points. A fixed multiplicative factor per history cancels exactly. Independent fractional rate errors of RMS $\alpha$ at the four endpoints add a width
$$
 \alpha\sqrt{2(100+P_A)^2+2(100+P_B)^2}=199.39\alpha
$$
in quadrature. The ratio falls to 3.20 at 100 parts per million and reaches one around 325 parts per million. These examples assume independent errors, exact radii and no other sources of noise. They are hypothetical precision tests.

## Two ways to change the material

The [18 mean histories](sensitivity.csv) vary the orientation seeds by 10% or use a common threshold changed by 1%, 5% or 10% in either direction. Every tested matched pair keeps a change difference between −0.072 and −0.064 percentage points. This check alone says little about fluctuation size.

**Different receivers.** Keep A fixed. A coarse search can miss a narrow interval of B thresholds. The [denser search](threshold.csv) found sign changes between 0.902 and 0.904 and between 0.918 and 0.920. A separate [root solve](matches.csv) gave 0.9025233 and 0.9188443, both reproducing A's mean $P$ within $6\times10^{-12}$ points on this discretization. This is numerical agreement at two sampled branches. No uniqueness or completeness is claimed. Keeping these factors fixed at 640 cells leaves residuals of +0.000033 and +0.000087 points for B minus A. The [individual B widths](retune.csv) increase from 0.002593 to 0.09961 and 0.07371 points. The [third-radius readouts](readout.csv) give rate ratios 2.04 and 0.52 and mass ratios 0.25 and 0.22, respectively. Equal means of one quantity leave other aspects of the histories different.

**Same receivers.** Apply the fitted factor also to [A](common.csv), leaving everything else unchanged. The difference persists, but the widths change even more.

| Common factor | A minus B in points | Width in points | Ratio | Ratio at 640 cells | Ratio at 256 levels and 320 cells |
|---:|---:|---:|---:|---:|---:|
| 1 | −0.064852 | 0.003709 | 17.486 | 17.486 | 17.501 |
| 0.9025233 | −0.070457 | 0.132250 | 0.533 | 0.533 | 0.533 |
| 0.9188443 | −0.065799 | 0.106786 | 0.616 | 0.620 | 0.619 |

The [alternate cutoff](cutoff.csv) keeps the qualitative ordering. The [NumPy calculation](holdout.csv) finds the last sampled nonzero interaction for B near radii 3.221, 3.852 and 3.701, respectively. These are sampled endpoints through emitter age 0.400. In particular, an instantaneous subtracted energy at 3.75 need not be a final particle energy. The reference endpoints are after the interaction in the simulated interval, while the lower adopted thresholds extend the interaction into the comparison window. No rate for chemical equilibration, collision term or late-time stability follows from this test.
