# From a moving front to a detector reading

The question is whether a pair of measurements preserves the predicted change of order. We first apply an absolute signal threshold. Then we ask a narrower question about two known, displaced templates. Each comparison concerns two distinguishable weak launches or two repeatable runs in the same geometry. Resolving a superposition of unknown waves is a separate problem.

## 1. Coordinates and controls

Use the reduced histories of the [matched shell](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md) at the earlier study's launch origin. Set the anti-de Sitter radius to one. Launch clocks are $e_1=0$ and $e_2=.030$, centers $c_1=0$ and $c_2=.03000000214$, radius $\rho=.4/47$, and observation clocks $f=.036,.096$. All clocks here are shell conformal times. Angles in the tables are radians unless marked otherwise.

For launch $i$ put $L_i=f-e_i$. A light ray confined to the shell would reach $X_i^0=c_i+\rho+L_i$. With the bulk path allowed the [geometric calculation](../HDBLAST_COMPACT_PULSE_20261214/order.md) gives $X_i=c_i+\rho+\Theta(e_i,f)$. The gap is

$$
 g=X_1-X_2=\Theta(0,f)-\Theta(.030,f)-.03000000214 .
$$

A negative gap puts the later launch ahead. The four primary backgrounds combine input histories 0 and 1 at refinement 16384 with reflection amplitude $R=-.3,+.3$. The ray calculation in [sensors.py](sensors.py) checks the primary results against both corresponding archived interval records. The comparison spans −1.755 to −1.368 nanoradians at the first clock, then +2.898 to +8.258 at the second (outward rounding). All four predict a reversal. The old intervals use a larger set of cases. The numerical wave grid cannot resolve $g$ at this scale.

Use the two matched sources $(p,m)=(12,6),(6,2)$ in [design.md](design.md). The stress profiles have different temporal and angular derivatives. For each launch use the actual radius history with $\mathcal B=1$. The first and second calibration factors in [calibration.csv](calibration.csv) are computed on a half-step background grid for $M=1920$. Decimation by two changes each calibration by less than $10^{-10}$ relatively. This checks interpolation sensitivity. The norm fixes a reference for linear response. A physical perturbation can be scaled down, with thresholds scaled accordingly. It does not fix the radiated energy, the work performed by the source, or the strength of any cosmological event.

## 2. Thresholds on the numerical wave

[profiles.py](profiles.py) uses the [local angular impulse solver](../HDBLAST_COMPACT_PULSE_20261214/direct.md) with time step $h=.096/M$, angular spacing $d=rh/199$ and $r=100$ here. The second launch starts at step $5M/16$ and the first reading at $3M/8$. The matched scalar drive uses the physical radius factors for both profiles. At each of 4,601 positions, convolve the even numerical Green column with the analytically differentiated cap on a lattice through that receiver. Include sites on both sides of zero. Apply the angular tensor operators and undo the radial rescaling. We retain the raw numerical field, including any signal ahead of the physical front.

Use the lag coordinate $u=X_i^0-x$ along the arc. Sample $u$ from −500 through 11,000 microradians in steps of 2.5. This is a receiver sampling interval independent of the propagation mesh. The measured scalar is $H=\sqrt{H_+^2+H_\times^2}$. The finite aperture averages **magnitudes** across a box centered on each receiver, with trapezoidal integration over 80 subintervals spanning 200 microradians. The other control is a point measurement. A real instrument with a signed strain response would require its own transfer function.

For each level $10^{-3},10^{-5},10^{-7}$, scan inward from outside the numerical support and linearly interpolate the first upward crossing $u_i$. The selected outer limit suffices because the discrete reach above shell light is at most $2(j-1)d-L_i$ after $j=L_i/h$ steps, less than 500 microradians for these runs. The inferred gap is

$$
 \widehat g=(X_1^0-u_1)-(X_2^0-u_2)=u_2-u_1-2.14\times10^{-9}.
$$

The same sign convention applies to both clocks. Only a negative reading followed by a positive one records the specified overtake.

| Source | First gap, microradians | Second gap, microradians |
|---|---:|---:|
| Gradual $(12,6)$ | −738.541 to −321.981 | −214.389 to −90.607 |
| Sharper $(6,2)$ | −533.925 to −105.160 | −204.749 to −36.989 |

These are ranges across histories, apertures and levels at $M=1920$, rounded outward. For example, history 0 with $R=-.3$ and the gradual point response at $10^{-5}$ yields −472.788 and −132.969 microradians. The early pulse gains ground in the readings, but the later one still appears ahead.

[detector.csv](detector.csv) has 288 rows, two clocks for each of $4\times2\times3\times2\times3=144$ choices of history, source, mesh ($M=480,960,1920$), aperture and level. Every measured gap is negative. The maximum gap change from 960 to 1920 is 2.043 microradians or less, and less than 3.37% of the corresponding fine-grid magnitude. These are correlated tests, with 24 pairs of wave integrations. [snapshots.csv](snapshots.csv) contains the magnitude samples for both sources at both clocks and launches for the example above at $M=1920$.

The [energy bound](energy.md) is a continuum result. The ranges here are empirical mesh comparisons. Mesh differences exceed the target ray scale in many cases. The previous smooth-source error analysis does not automatically extend at the same order to the less regular source. No uniform error bound on the crossings is asserted.

## 3. How hard is a known displacement to measure?

Use 445 boxes of half-width 100 microradians per launch, centered at lags −300 to 10,800 microradians in steps of 25. The grids are registered to each pulse's own shell-light reference, so their absolute positions differ by 2.14 nanoradians. Integrate the piecewise linear interpolant between displaced endpoints, including fractional steps. This sliding aperture is a finite window into the pulse.

For the first benchmark compare the original profiles with copies displaced outwards by $-g$ for launch 1 and $+g$ for launch 2 at that clock. A positive outward displacement $\Delta$ samples the old profile at $u+\Delta$. The assigned gap of the alternative is $g-2g=-g$. **These displacements come from ray shooting supplied to the test.** They do not measure a shift from the wave grid. The shifts differ between clocks, so this pair of alternatives does not specify a single second history.

Normalize each vector of readings to unit Euclidean length, stack the two and divide by $\sqrt{2}$. Denote the two resulting unit templates by $v,w$, their midpoint by $b$ and their distance by $D$. This removes overall gains before adding hypothetical noise. With equal prior probabilities and independent Gaussian readout errors of standard deviation $\sigma$ per entry **after** normalization, the optimal decision is the sign of $(v-w)^T(y-b)$. The two projected means are $\pm D/2$ on a unit axis. Thus

$$
 P_{\rm error}=\Phi(-D/(2\sigma)),\qquad
 {\rm SNR}_{95}=2\Phi^{-1}(.95)/D,\qquad {\rm SNR}=1/\sigma .
$$

Here $\Phi$ is the standard normal distribution function. Noise before taking magnitudes or normalizing, correlations between overlapping boxes and uncertain geometry would change this benchmark. Deterministically, all errors of norm less than $D/2$ preserve the nearest-template label. At $D/2$ the midpoint is compatible with both.

[shift.csv](shift.csv) reports 16 such comparisons at three resolutions. At $M=1920$ the ideal pair SNR needed for 95% correct classification ranges from about 838,000 to 8.52 million. The absolute projection of $v_{1920}-v_{960}$ along the fine-grid decision axis is **1.82 to 329 times** the half-distance (outward rounding). Even a visibly small change of waveform can dominate this test.

## 4. Removing specific numerical errors

For each known background, pulse family and clock use $(M,r)=(960,100)$ as reference. Take changes of the template midpoint from this reference for the following ordered list of meshes

$$
 (480,100),\ (960,102),\ (640,100),\ (480,102),\ (640,102).
$$

Build a matrix from the first 0, 1, 2 or 5 columns. In the shared case both launches use the same coefficients. In the separate case use a block diagonal matrix, allowing coefficients to vary between launches. Let $U$ span the retained left singular directions of the matrix using singular values above $10^{-8}$ times the largest in each block. For the reference templates set

$$
 a=\frac{(I-UU^T)(v-w)}{\|(I-UU^T)(v-w)\|},\qquad
 T(y)=a^T(y-b).
$$

This unit filter maximizes the reference half-distance among unit linear filters orthogonal to those directions. Indeed, for any allowed axis, its inner product with the template difference equals its inner product with the projected difference. Cauchy–Schwarz bounds that by the projected norm, attained by $a$. This construction only protects against the selected linear subspace.

On each test calculation form $A=T(v_{\rm test})$, $B=-T(w_{\rm test})$. A comparison passes only if **both** are positive. One wrong label suffices for failure. The worst signed margin is $\min(A,B)$ and the reported relative value divides this by $T(v)$. The retained fraction compares $T(v)$ to the raw reference half-distance. In the ideal Gaussian model the SNR for at least 95% correct classification for each label is $\Phi^{-1}(.95)/\min(A,B)$ for positive margins. Otherwise the table gives NA.

| Number of changes | Coefficients | Development passes / 48 | Additional passes / 16 |
|---:|---|---:|---:|
| 0 | Raw | 0 | 0 |
| 1 | Separate | 32 | 0 |
| 1 | Shared | 32 | 0 |
| 2 | Separate | 32 | 16 |
| 2 | Shared | 47 | 16 |
| 5 | Separate | 47 | 16 |
| 5 | Shared | 48 | 16 |

[filter_scores.csv](filter_scores.csv) tests $(1920,100),(1440,100),(1440,102)$ using all four primary backgrounds. We selected the five shared changes after exploring these results. [additional.csv](additional.csv) uses the same two input histories at $R=\pm.125$ and test mesh $(1280,101)$ with the recipe fixed before the additional simulations. We recalibrate at each known background on the six original training meshes. Unit normalization cancels the scalar calibration factor. The selected filter retains at least 30.48% of the reference margin on the development set and 30.51% on the additional set. The worst ideal SNR requirement is about 54.3 million and 23.3 million respectively. There is no fit to real data or statistical independence among these comparisons.

## 5. Transfer to a different wave calculation

[spectral.py](spectral.py) repeats the test using the [periodic sine expansion](../HDBLAST_COMPACT_PULSE_20261214/direct.md#the-comparison-with-periodic-waves) with an independently discretized radial equation. We use $n=24,48,\ldots,N$ for $N=6144,12288,24576$. The angular period is $2\pi/24$. The nearest extra source copy lies farther than $1.001L_i$ from every evaluation position, beyond the continuum reach with the stated coefficient bounds. A finite sum still has leakage. The two solvers share the physical reduction, shell background, profiles and readout.

Use history 0 with $R=-.3$ and history 1 with $R=+.3$, both profiles and $M=1280,1920$. This gives 24 settings per clock. Keep the entire filter calibration on the direct grids. The first two rows are the original single-clock test. The last row supplies an additional control.

| Comparison on periodic waves | Raw passes / 24 | Five shared changes, passes / 24 |
|---|---:|---:|
| Reverse first gap | 0 | 0 |
| Reverse final gap | 0 | 15 |
| First clock with fixed displacement from final gap | 0 | 0 |

For the fixed control, set $d=g(.096)>0$. Translate the first center by $-d$ and the second by $+d$ **at both clocks**, with receiver coordinates held fixed. Rotational symmetry along the chosen arc, transporting the source frame with it, permits these constant translations of the separately launched fields. The alternative gap is $g(f)-2d$, negative at both clocks. This changes launch placement. It gives a consistent no-overtake comparison within the same propagation model. We implement it by shifting interpolated profiles. In [spectral.csv](spectral.csv) the final rows at clock .096 serve both tests since both choices there coincide. The fixed rows at .036 use training templates with that same fixed displacement. No periodic simulation enters training.

Even at $M=1920,N=24576$, the projected filter passes **zero of four** first-clock comparisons and three of four final ones. The high success rate within one solver does not transfer. We have neither a continuum template nor the accuracy to assign the discrepancy entirely to one solver. Changing cutoff alone leaves the early failures in place.

## 6. A calibration limit even with perfect waveforms

If each launch's angular registration can independently be wrong by up to $\epsilon$, the original and fixed alternatives can produce identical registered profiles whenever $\epsilon\ge d/2$. Give the original offsets $(-d/2,+d/2)$ and the alternative the opposite offsets. Their total translations coincide at both clocks, before any aperture or noise. This is a worst-case ambiguity. A common shift of both launches cancels in the position difference. In the nominal example $d=3.58887$ nanoradians, so an allowance of 1.795 nanoradians per channel already suffices for ambiguity. Knowing the relative registration matters as much as controlling waveform bias.

A more informative next experiment would fix the source positions independently, vary the propagation law and compare both clocks together. Require both numerical solvers to predict the detector response within the decision margins on unseen cases. One must also test ordinary propagation with dispersion, multiple paths, calibration error and uncertain sources before making an inference about the geometry.
