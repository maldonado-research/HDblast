# The tensor power in each spatial degree

**Both solvers give the same 99% cutoffs in the example below.** This agreement concerns the sum over the computed degrees. The [analytic tail bound](tails.md) is a separate check on omitted modes. The [recollapse result](afterturn.md) prevents extrapolating these calculations to the present on the unmodified background.

## 1. Geometry, sources and readout

Use the [earlier reduced background](../HDBLAST_ANGULAR_RESOLUTION_20261214/background.py) with input 0-16384, mass parameter .08 and reflection amplitude $-.3$. Select the two [calibrated compact profiles](../HDBLAST_FRONT_DETECTION_20261214/design.md) of radius $2/235$ radians. Each stress is scaled separately to unit integrated squared stress on its actual radius history. The early launch is at conformal time 0 and the late one at .030. Both are after the first reflected signal reaches the moving shell. Use observations at .036, .048, .072 and .096. In the delayed-channel clock the conformal origin is at 3.4, with unit interval corresponding to the initial dimensionless radius. The waves are weak probes. Linear scaling can restore a small physical amplitude.

At each clock compute [both curl powers](ensemble.md#2-isotropic-covariance-and-power-normalization) of one source of the original orientation convention $s=+1$. Define $V=2\pi^2$, $d=n^2-4$ and let $(u_n,v_n)$ be the two real scalar responses including the common factor $QD_n$ and the extra $n$ on the second channel. Then

$$
 P_{n,\pm}=\frac{d}{5 V^2}(u_n\pm v_n)^2,
 \qquad P_n=\frac{2d}{5V^2}(u_n^2+v_n^2).
$$

This is the sphere average of the contribution to $H:H$ in the metric convention $\delta g_{ij}=2a^2 H_{ij}$. A single launch gives the same summed norms for every location and proper rotation. Spatial averaging does not imply statistical independence of coefficients. Changing the source's mirror convention interchanges the two columns. An equally weighted population of both mirror types has zero expected difference in the two sectors even when a single source has a large difference.

## 2. Independent spatial discretizations

[modes.py](modes.py) reuses the [direct angular algorithm](../HDBLAST_COMPACT_PULSE_20261214/direct.md) and the [implicit characteristic calculation](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md). The background and tensor source formulas are shared. Use $h=.096/M$ with $M=480,960,1920$. Launches and samples occur on exact step indices. Every integer $3\le n\le3072$ is retained.

* **Angular.** Evolve the even Green column for an impulse at one angular site, with spacing $\Delta=100h/199$. For a mode of frequency $n$ take the multiplier $G_0+2\sum_{k>0} G_k\cos(nk\Delta)$. Translation invariance gives this expression directly by substituting a discrete plane wave into the convolution. The finite impulse has no omitted sites because the lattice has a finite dependence region. There is no factor of $\Delta$ for a unit Kronecker impulse. The lowest grid Nyquist rate exceeds the largest retained $n$. Use the analytic cap coefficient at each degree. The calculation compares modal responses without a sampled cap alias sum.
* **Radial.** Advance the radial equation separately at each angular eigenvalue $n^2-1$. The implicit potential quadrature is different from that of the angular lattice. Batching the independent columns saves memory. Both solvers use the same two junction drives and divide the rescaled field by $a^{3/2}$ on the shell.

For the first launch at .096 the angular results at 1,920 steps are

| Source $(p,m)$ | Summed power | $n_{10}$ | $n_{50}$ | $n_{90}$ | $n_{99}$ | Signed power fraction |
|---|---:|---:|---:|---:|---:|---:|
| $(12,6)$ | $9.03668\times10^{-8}$ | 782 | 1104 | 1449 | 1716 | .84704 |
| $(6,2)$ | $1.68688\times10^{-7}$ | 583 | 820 | 1054 | 1227 | .94284 |

The quantile $n_q$ is the first degree at which the cumulative power reaches $q$ percent of the **finite sum**. The signed fraction is $\sum(P_{n,+}-P_{n,-})/\sum P_n$. The values refer to the driven wave. The earlier 1807 and 1616 refer to a static reference **source stress**. Those are different quantities. [Individual powers](powers.csv) · [All 96 summaries](window.csv)

[comparison.csv](comparison.csv) reports two discrepancies. For power vectors $P,Q$ indexed jointly by degree and curl sign use $|\sum(P-Q)|/\sum P$ and $\sum|P-Q|/\sum P$, where $P$ comes from the angular solver. Taking maxima over clocks and launches gives

| Design | Steps | Total discrepancy | Sum of absolute discrepancies |
|---|---:|---:|---:|
| Gradual | 480 | 1.2953% | 15.4827% |
| Gradual | 960 | 0.3289% | 3.9075% |
| Gradual | 1920 | 0.0827% | 0.9775% |
| Sharper | 480 | 0.3904% | 6.1852% |
| Sharper | 960 | 0.0993% | 1.5503% |
| Sharper | 1920 | 0.0250% | 0.3875% |

The approximately fourfold improvement per refinement is a numerical consistency check. No continuum lower bound follows from a comparison of two computed finite sums. The high-degree velocity bounds near the cutoff are too loose to promote these displacement quantiles into energy quantiles.

## 3. Simulated populations at two launch times

The earlier [clock identity](ensemble.md#3-a-transfer-independent-test-using-several-clocks) has an extension when the number of independently measured clock combinations equals or exceeds twice the number of independent launch populations. Concatenate their two-column transfer matrices into $X$, absorbing positive strength factors into the columns. If the columns are independent, on the range of $S$ the generalized eigenvalues of

$$
 S=XX^T,\qquad D=X\,\operatorname{diag}(\xi_1 J,\ldots,\xi_q J)\,X^T,
 \quad J=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad Dv=\lambda Sv
$$

are the multiset of pairs $\pm|\xi_i|$. Indeed $X^T$ maps that range bijectively to the column-coordinate space, reducing the eigenproblem to the block diagonal matrix. The spectrum alone assigns neither the signs nor the launch labels. Dependence of columns, different propagation for the two curl signs or additional unknown covariances spoils this reduction.

Test two populations with one unit squared-stress budget each in expectation, imbalance $.6$ and $-.2$, using the four clocks. For each design and solver evaluate at five example degrees with $M=1920$. The clean computation recovers all four eigenvalues within $10^{-5}$ in all 20 rows. This is an internal algebra check with the same matrices in synthesis and inference.

**The loss of precision under a small additional background matters.** Normalize $X$ by its Frobenius norm so $\operatorname{tr} S=1$. Add $10^{-5}I$ to both curl covariances. This shifts $S$ by that matrix and leaves $D$ unchanged. For the gradual source and angular solver the largest eigenvalue falls from .6 to .06888 at $n=100$, yet remains .59866 at $n=1512$. The corresponding condition numbers of $X$ are about 105,304 and 474. The [full table](mixture.csv) retains both extremes. The additional component is a sensitivity example. There is no instrument model here or demonstration that two cosmological epochs of the same realization are separately observable.
