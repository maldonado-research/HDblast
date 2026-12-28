# Independent check of the activation windows

[Program](switch.py) · [Events](switch.csv) · [Paired perturbations](switch_response.csv) · [Tangency](switch_tangency.csv)

The [uniform-radius solver](../HDBLAST_INDUCED_EXPANSION_20261228/independent.md) evolves rescaled bulk fields and oscillator amplitudes in rotating coordinates. It shares the material, initial preparations, equations and subtraction prescription with the inverse-radius calculation. This checks their numerical implementation at **128 complete levels**.

## Counting the windows

At every accepted step through emitter proper time $u=0.400$, evaluate
$$
X=|\Phi|^2/(0.0055r)^2-1,\qquad
X_R=2\Phi\cdot\partial_\tau\Phi/[(0.0055r)^2Rk].
$$
Here $r$ scales the coupling threshold, $R$ is the increasing receiver radius, $k=R^{-1}dR/d\tau$, and $\tau$ is receiver proper time. The code finds all real zeros of the piecewise cubic Hermite interpolant in $R$. For these five cases they agree in count with the sampled sign changes. Each row below gives the 320-cell windows where $X>0$. The lower and upper values of $r$ come from [the earlier matches](../HDBLAST_INDUCED_EXPANSION_20261228/matches.csv) without refitting.

| Source | $r$ | First window in $R$ | Second window in $R$ |
|---|---:|---|---|
| A | 1 | 2.216410 to 2.782064 | 3.006491 to 3.202595 |
| B | 1 | 2.216410 to 2.782064 | 3.006140 to 3.222116 |
| B | 0.90252330 | 2.203410 to 3.853569 | none |
| B | 0.91 | 2.204395 to 3.812661 | none |
| B | 0.91884432 | 2.205563 to 3.070889 | 3.219990 to 3.707550 |

A local cubic spline through eight samples checks each simple zero. Its discrepancy below $3\times10^{-8}$ measures interpolation sensitivity only. The counts persist from 160 to 320 cells. The largest radius shifts stay below $7.01\times10^{-5}$ for A and $2.67\times10^{-5}$ for B. Halving the time step at 320 cells shifts B radii by at most $3.20\times10^{-8}$. At 640 cells B still gives the same counts. The largest 320-to-640 shift is $8.06\times10^{-6}$, at the nominal reopening. The final shutoff radii shift by at most $2.31\times10^{-6}$.

The event CSV lists opening and closing roots in order, $u$, $\tau$, conformal time $\eta$, and the minimum absolute $X$ at interpolated extrema. The last six columns are maximum absolute residuals over the whole history for the mass, matter energy, charge, expansion rate from integrated acceleration, independently integrated trace, and quantum energy. The B quantum residual at 160 cells peaks just below $2.18\times10^{-5}$ at $r=0.91$ and drops below $7.81\times10^{-7}$ at 320 cells and $2.91\times10^{-8}$ at 640 cells for this case. These are convergence diagnostics. They cannot exclude unresolved structure between steps, later reopening, or changes with the mode cutoff.

## What moves a crossing

For B set $z_{10}=\epsilon/10$ real for the entire multiplet. Each signed history includes the even launch energy $10\epsilon^2/(1-\epsilon^2/100)$. Compare centered differences of the roots themselves with $-\partial_\epsilon X/X_R$ evaluated at each unperturbed root. These deliberately prepared states test a directional derivative. They give no probability distribution for the vacuum.

With $|\epsilon|=10^{-4}$ the 320-cell nominal derivatives $dR/d\epsilon$ are $0,-0.024703,-0.035421,-0.008202$. For $r=0.91$ they are $0,-0.034258$. Halving either the perturbation or the time step reproduces these rounded values. Direct and implicit estimates agree within $5.8\times10^{-11}$ across these tests. Both estimates use the same interpolated histories. The first zero is consistent with the absence of a linear energy change prior to activation. Later crossings are sensitive to the accumulated response.

## When the window splits

For B at 320 cells, locate the stationary minimum of the same interpolant in $3.02<R<3.25$. Verify positive values at both ends and solve for the threshold factor at which the minimum vanishes. Each trial integrates the coupled system past the trough. At the half step use a bracket of width $2\times10^{-6}$ around the first estimate.

The threshold is $r_*=0.91120286759$ at the original time step and $r_*=0.91120286945$ at half step. In the latter calculation $R_*=3.1782775$, $X_{RR}\simeq 328.04$, and the slope of the trough depth from the narrow bracket is $X_r\simeq -173.36$. A quadratic expansion therefore predicts a local inactive gap in radius of about $\Delta R=2.0562\sqrt{r-r_*}$ just above the threshold. This is a local numerical estimate at fixed radial grid and harmonic cutoff. Extra digits identify the calculated tangency for comparison between methods.

## Reproduction

With NumPy and SciPy, run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB switch.py` here to check the B nominal events at 320 cells. Add `--full` to check all three tables and `--full --write` to replace them. The full run takes several minutes on one CPU. The `refine` column gives the time-step divisor. The earlier solver caps A's step at $2.5\times10^{-5}$ after $u=0.21$ on both A grids used here.
