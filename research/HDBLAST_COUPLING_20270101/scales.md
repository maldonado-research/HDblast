# Which histories can fit both length tests?

[Wall histories](response.md) · [Fluctuation transfer](spectator.md) · [All 48 calibrations](scales.csv) · [Replay](experiment.py)

**No cold calibration in this sample reaches the required length.** Four of 16 histories pass both size and momentum checks with a massless spectator prepared at $p=2H_{\rm phys}$. Seven pass with preparation at $5H_{\rm phys}$, where the starting momentum already exceeds the inverse bulk length. Here $p$ in a mode calculation denotes physical momentum.

These are internal tests of a chosen thermal history, cutoff and fluctuation prescription. Fitting one amplitude cannot determine whether the model explains the microwave background.

**Quantum interpretation.** A [separate check](../HDBLAST_STATE_TEST_20270101/README.md) finds that the classical evolution used below violates canonical quantum uncertainty in all 32 finite-momentum examples. See that study for a completely positive alternative and recalculated lengths.

## A lower bound independent of the duration

Use natural units and the [previous entropy ruler](https://github.com/maldonado-research/HDblast/blob/23c7ddc689e03138950bdf55bbd9e502b4a18e25/research/HDBLAST_IGNITION_20270101/ruler.md). Identify the shell with the complete closed spatial section. The physical radius is $RL$, $L$ is the bulk length, $\ell=\bar M_4 L$ and $H_{\rm phys}=H/L$. Assume the radiation at $H=.01$ is visible and thermal with $g_s=g_\rho=106.75$. In these 16 aligned runs the ratio $2r/E$ exceeds .9999 at that cut. The calculation assumes conservation of visible entropy thereafter. With $\theta(r)=[180r/(\pi^2g_\rho)]^{1/4}$ this gives today's radius

$$
 \mathcal R_0=C\sqrt\ell,\qquad
 C=\frac{2e^{N_c}\theta(r_c)}{T_0}(g_s/g_{s0})^{1/3}.
$$

Subscript $c$ denotes the cut. Use $T_0=2.72548$ K, $g_{s0}=43/11$, and convert $C$ to Mpc. Set $D_H=c_{\rm light}/H_0$ with $H_0=70$ km/s/Mpc. Test curvature magnitude $K=(D_H/\mathcal R_0)^2\le.001$ and launch momentum $\chi=p_i(k_h)/M_5\le1$ for $k_h=.20$ per Mpc, with $M_5^3=\bar M_4^2/L$. This assumes that the high mode existed at launch with $R_i=2$. Using large harmonics as a continuum,

$$
 \chi=\frac{k_h C}{2\ell^{1/6}},\qquad
 \ell\ge \max\left[\frac{D_H^2}{.001 C^2},\left(\frac{k_h C}{2}\right)^6\right].
$$

The first requirement decreases with $C$ and the second increases. Equalizing them gives a bound for **any** thermal conversion factor $C$ under these two benchmarks,

$$
 \ell\ \ge\left(\frac{k_h D_H}{2\sqrt{.001}}\right)^{3/2}
 =1.57610\times10^6 .
$$

This also follows from the earlier $K\chi^2$ identity. It explains how adding expansion can help curvature while hurting launch momentum. The chosen $K$ and $M_5$ tests are illustrative. Dropping the assumption of modes at launch removes the second inequality.

## Fixing the length at each pivot

Following the earlier study, use a [Planck-based reference](https://arxiv.org/abs/1807.06209) $A_s=2.1\times10^{-9}$ at $k_*=.05$ per Mpc. On the descending field branch after shutoff solve simultaneously for the pivot time and length,

$$
 2e^{N_*}H_*=k_* C\sqrt{\ell},\qquad
 A_s=\frac{H_*^4}{24\pi^2v_*^2\ell^2}S,\qquad
 Y=\frac{T_*}{H_{\rm phys,*}}=\frac{\theta(r_*)\sqrt\ell}{H_*}.
$$

Use $S=1$ for the cold normalization (row code $X=0$). For $X=2,5$ use the [spectator](spectator.md) variance $S=S_{\rm seed}+K_{\rm kick}Y$. Freeze the coefficients at the pivot, assume a free-field seed at $p/H_{\rm phys}=X$, and let only the independent $\Gamma$ bath supply white noise. This is a classical sensitivity study. The massless spectator is a proxy for a rolling field with large drag. The earlier existence of a mode and its later preparation are separate assumptions.

For each calibration, substitute the first equation for $\ell$ before root-finding in time. This procedure selects a post-turn root without assuming global uniqueness. The roots found with $S=1$ all give $\ell$ between $1.425$ and $1.427$ million. The universal bound excludes those calibrations even before testing the particular $C$. At $X=2$ the fitted $\ell$ is close to $2.97$ million. The actual $C$ now determines the outcome.

| Response time | E-folds | $10^3 K$ at $X=2$ | $\chi$ at $X=2$ | Which test fails |
|---:|---:|---:|---:|---|
| 0 | 63.7002 | .067 | 2.539 | Momentum |
| .003 | 62.7954 | .407 | 1.028 | Momentum |
| .0032 | 62.7339 | .460 | .966 | Neither |
| .00343 | 62.6630 | .530 | .900 | Neither |
| .0036 | 62.6104 | .589 | .854 | Neither |
| .004 | 62.4864 | .754 | .754 | Neither |
| .0045 | 62.3305 | 1.030 | .646 | Curvature |
| .01 | 60.5623 | 35.344 | .110 | Curvature |

These are selected samples. The grid was chosen after exploration and concentrates near the change in outcome. Counts are not probabilities or evidence for the chosen parameters.

## How much depends on the assumed state?

At $\tau=.00343$, $C=107.923$ Mpc. With $X=2$ the fitted seed contributes 4.3304 and classical noise contributes only .0722. The seed accounts for about **98.4%** of the proxy variance. The same history with cold normalization gives $K=.0011044$ and $\chi=1.0173$, missing both.

One can instead put the length exactly at the history's geometric floor, $\ell=1.58006\times10^6$, and solve for the variance required there. Recompute the pivot at that length. The result is $S_{\rm req}=1.23027$. If one scales the initial covariance by a factor $a$ while leaving the kicks fixed, the boundary requires

$$
 a=(S_{\rm req}-K_{\rm kick}Y)/S_{\rm seed}=.2720 \quad (X=2).
$$

This is a sensitivity calculation at the boundary. A freely adjusted seed has no predictive power. Even when $X=2$ gives $pL=.564$, the pivot temperature in that prescription has $TL\simeq17$ and the drag has $\gamma/H\simeq35$. A four-dimensional thermal description needs justification. The next physical test must evolve the initial state, the directional channel, the fluid and the metric together, including the noise required by their microscopic couplings.

## A preparation that respects the single-mode uncertainty bound

Uniformly scaling both variances of a pure vacuum by $.2720$ at fixed commutator would violate the uncertainty relation. Instead, retain the determinant of the initial covariance $P$ in the [spectator calculation](spectator.md). Factor $P=LL^T$ with a real Cholesky matrix $L$ (unrelated to the bulk length here). Let $w=(A(X),B(X))^T$ be the late projection vector for zero initial memory. For $u=L^Tw/\|L^Tw\|$ take

$$
 P_a=L\,[a uu^T+a^{-1}(I-uu^T)]\,L^T .
$$

This leaves $\det P_a=\det P=X^6$ while $w^T P_a w=a w^T P w$. With respect to the pure reference state this is a single-mode squeeze. In whitened quadratures the scaling of the complementary variance is $3.677$, the squeeze parameter is $-\ln(a)/2=.6510$ and the occupation relative to the reference vacuum is $\sinh^2(.6510)=.4872$. This is the smallest magnitude of pure squeezing that reduces the projection by this factor. The Rayleigh quotient along the measured direction cannot be smaller than the least eigenvalue, and the construction aligns that eigenvector with the projection.

[Independent boundary check](seed.py) recomputes the trajectory with Radau and verifies the determinant and reference amplitude at the floor. This is a kinematic example at one pivot. It neither prepares such a state dynamically over a band nor makes a classical damping equation into a quantum channel. A quantum extension must preserve the commutators during propagation and include the noise of the dissipative ports.
