# Shell inputs from contact through the early wave thresholds

The archive supplies two distinct ways to initialize the receiver. At first contact the wave has density $10^{-60}$ and the inherited reservoir is empty. A later start uses a state from a [Cloud 5](https://doi.org/10.5281/zenodo.25134675) passive trajectory. At the reference density $10^{-33}$, the electric field is already about $10^{-4} E_0$. Such a start inherits a small reservoir and makes an assumption about the preceding current. The stored states do not determine an incoming quantum state.

The input uses both incident pulses and 8,192 or 16,384 source steps. The passive reference has harmonic $n=3$, $K=1000$, $B=5.201356182053545\times10^9$ and $\nu=320000$. In receiver time $t$, the two real components obey
$$
 \dot X=3Y/a,\qquad
 \dot Y=(Bu-3/a)X-(\nu/a)Y,\qquad
 \dot Z=(\nu/a)|Y|^2 .
$$
Here $Z/a^4$ is the reservoir density. Only the wave counts toward each threshold,
$r_{\rm w}=(|X|^2+|Y|^2)/(2a^4)$.
Times below are measured from first contact in the passive reference. A continuation with a new current can reach the same density at a different time or never reach it.

| $r_{\rm w}$ | Pulse 0, 16,384 | Pulse 1, 16,384 |
|---|---:|---:|
| $10^{-37}$ | 0.003016994789 | 0.003009896845 |
| $10^{-35}$ | 0.003399354513 | 0.003392490078 |
| $10^{-33}$ | 0.003798370749 | 0.003791783031 |
| $10^{-31}$ | 0.004217157255 | 0.004211000251 |
| $10^{-29}$ | 0.004659451401 | 0.004654120076 |
| $10^{-28}$ | 0.004890958411 | 0.004886114958 |
| $10^{-27}$ | 0.005130272475 | 0.005125942895 |
| $10^{-25}$ | 0.005635692272 | 0.005632532975 |

Each crossing time differs by less than $1.5\times10^{-10}$ between source resolutions. The archive supports a check of this comparison, which by itself gives no continuum error bar.

## Units and initial conditions

Keep the same units at every start. With $L=50\times10^{-6}/(1.973269804\times10^{-16})\ {\rm GeV}^{-1}$, $\epsilon=2\times10^{-25}$ and $M=2.435\times10^{18}\ {\rm GeV}$, use
$$
 E_0=\sqrt{6}M\sqrt\epsilon/L,\quad
 \Omega_0=\sqrt{0.303 E_0},\quad
 \mu=0.000511\ {\rm GeV}/\Omega_0,\quad
 \lambda=L\Omega_0,\quad s=\lambda(t-t_*).
$$
The JSON fields for these four constants are E0_GeV2, omega_GeV, mu and rate. The clock has $452540941.06<\lambda<452540941.07$. The passive interval from $10^{-33}$ to $10^{-25}$ spans between 831463 and 831464 units of $s$ for pulse 0, and between 833014 and 833015 for pulse 1.

Select one entry in the inputs dictionary using a key such as "0-16384". Its crossings dictionary has a "contact" entry and one entry per exponent, e.g. "33". Each entry stores $t,a,H,\phi,u,j,X,Y,Z$, the wave density, two mass values, and the following normalized data. At the selected start $t_*$, set
$$
 d=a_*^2\sqrt{\epsilon},\qquad p=Y_*/|Y_*|,\qquad
 R=\begin{pmatrix}p_1&p_2\\-p_2&p_1\end{pmatrix},\qquad
 x=RX_*/d,\quad y=RY_*/d,\quad Z_{\rm prior}=Z_*/d^2.
$$
Use this same rotation and $d$ throughout that continuation. With $\alpha=a/a_*$, the physical electric vector in this basis is $E_0 y/\alpha^2$, up to the overall sign convention. The comoving quantity prior_pool equals $Z_{\rm prior}$. If kept inert it contributes $\epsilon Z_{\rm prior}/\alpha^4$ to the receiver density. The passive law specifies the input history only. Once replaced, its drain must cease unless a separate drain is explicitly part of the new model.

At contact $p=(0,1)$, $x=(0,-c)$, $y=(c,0)$ with $c\simeq2.23606798\times10^{-18}$. To put the response axis along initial $X$, use $p=(1,0)$, $x=(c,0)$, $y=(0,c)$. At the later starts the tiny perpendicular magnetic component is susceptible to numerical cancellation. Its sign has no established precision.

At the exact $10^{-33}$ root of each stored interpolant the checks give
$$
 1.109\times10^{-8}<x_1<1.111\times10^{-8},\qquad
 9.99999993\times10^{-5}<y_1<10^{-4},\qquad
 5.976\times10^{-8}<Z_{\rm prior}<5.981\times10^{-8}.
$$
The initial wave contribution $W=(|x|^2+|y|^2)/2$ is exactly $5\times10^{-9}$ there, hence $W+Z_{\rm prior}<6.481\times10^{-8}$.

The gap_mass field preserves the incoming mass coordinate. The mass field projects onto the junction constraint with $H$ held fixed. Write $v=\phi/0.0012$ and
$$
 e=0.01272v^2(3-2v)+u^2/2+r_{\rm w}+Z/a^4,\qquad
 m=a^4\{H^2+a^{-2}-e(2+e)\}.
$$
The stored mass_correction is $m$ minus the incoming value before rounding. Its largest absolute value over the starts is about $7.72\times10^{-7}$. If a new sector carries additional initial energy the constraint must account for that energy too.

## Incident signal and exact interpolation checks

Each incident array contains pairs $[t,j]$ in absolute receiver time. Interpolate signed $j$ linearly between successive knots, evaluating it at $t_*+s/\lambda$. Coverage starts at zero and extends more than 0.0005 past the last threshold. The tests give $|j|<4.785$, $|\dot j|<108000$ on each open piece and
$$
 0.01306<\int_0^{t_{\rm end}} j^2\,dt
 =\sum_i\frac{t_{i+1}-t_i}{3}
 (j_i^2+j_ij_{i+1}+j_{i+1}^2)<0.01313.
$$
The integral measures incident flux alone. The receiver must also account for the returning signal. Prescribing the incident knots freezes the source history even if the continuation changes the receiver motion.

The first_state array supplies the original contact state. Beginning at zero-based incident index first_index, each row of knots stores the ten columns listed in columns followed by their receiver derivatives from the passive right-hand side. This shorter array begins one interval before the bracket for $10^{-37}$. The upper_index dictionary records the absolute right-hand index of each bracket. All incident times, stored values and derivatives are interpreted as the exact rational values of the binary64 numbers read from JSON.

On a segment of length $\Delta t$, the cubic Hermite polynomial for each component has Bernstein coefficients
$$
 \left(f_i,\ f_i+\Delta t\,\dot f_i/3,\
 f_{i+1}-\Delta t\,\dot f_{i+1}/3,\ f_{i+1}\right).
$$
The Bernstein basis is nonnegative and sums to one. The derivative has coefficients proportional to consecutive differences. Exact rational comparisons over the retained pieces show $a$ decreases and every component of $X,Y,Z$ is positive and increases. The wave density therefore increases strictly there. The script checks opposite signs at each bracket and bisects
$|X|^2+|Y|^2-2r_{\rm w,target}a^4$ 64 times, reaching a width below $2\times10^{-25}$ in $t$. The JSON stores rounded midpoint evaluations. The bounds on the projected components at $10^{-33}$ use monotone endpoint enclosures of all positive factors, squaring to avoid square roots. The time bounds use rational bounds on $\lambda^4$.

Run the standard-library check from this directory.

    python -I -B input.py

To repeat the four launches, add the path to the prepared Cloud 5 directory containing study/drain.py and its dependencies. This option uses NumPy, SciPy and patch.

    python -I -B input.py /path/to/prepared-cloud-5

The second command checks for earlier sampled threshold hits in the full passive traces, compares the extracted data with the archive to relative tolerance $5\times10^{-7}$ and repeats the interpolation tests on the fresh traces. Derived entries are checked against their own inputs to relative tolerance $10^{-13}$. Exact zeros must agree. The rational checks concern the specified interpolants. They do not certify the differential-equation solver or exclude a missed excursion before the stored Hermite interval.
