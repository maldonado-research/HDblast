# How fast does the fitted proxy spectrum change near the pivot?

[Study](README.md) · [Fitted lengths](fits.csv) · [Numerical checks](band.py)

Across the 120 fits, the local proxy index ranges from **0.96265 to 0.96373**, with running between **−0.0007361 and −0.0006735**. Each fit fixes the amplitude at one wavenumber. Computing a slope requires an additional assumption about the preparation at nearby wavenumbers. Here each mode begins at the same physical momentum in Hubble units, with the same momentum shift as the pivot.

## Holding the length fixed

Take a row of the [pivot calculation](calibrate.py). Keep its wall history, $C$, fitted $\ell$, response time $\tau$, preparation ratio $X$ and numerical shear $\alpha$ fixed. For $q=\ln(k/k_*)$ with $k_*=0.05$ per Mpc, find the crossing time on the post-turn branch from

$$
 N(t)+\ln H(t)=q+\ln(k_* C\sqrt{\ell}/2).
$$

Use the crossing values of the expansion rate $H$, field velocity $v$ and radiation density $r$. Apply the [transfer](transfer.py) separately with coefficients frozen at each crossing,

$$
 \Theta=\frac{\sqrt{\ell}}{H}\left(\frac{180r}{\pi^2 g_\rho}\right)^{1/4},
 \qquad
 \mathcal P(q)=\frac{H^4 S(H,\tau,X,\Theta,\alpha)}
 {24\pi^2 v^2\ell^2},\qquad g_\rho=106.75.
$$

Write $f(q)=\ln[\mathcal P(q)/(2.1\times10^{-9})]$. The index is $n_s=1+f'(0)$ and its running is $f''(0)$. For example, at $\tau=.00343$ the results are

| $X$ | Preparation | $n_s$ | Running |
|---:|---|---:|---:|
| 2 | $\alpha=0$ | .962654 | −.000700 |
| 2 | Minimum cost at pivot | .962657 | −.000700 |
| 2 | $\alpha=.5$ | .962967 | −.000689 |
| 2 | $\alpha=1$ | .963219 | −.000682 |
| 5 | $\alpha=0$ | .963274 | −.000686 |
| 5 | Minimum cost at pivot | .963290 | −.000685 |
| 5 | $\alpha=.5$ | .963665 | −.000674 |
| 5 | $\alpha=1$ | .963369 | −.000682 |

Minimum cost here refers to a [common shear](cost.md) across the oscillator frequencies. As an alternative, minimize that cost anew at every $k$ for the 30 rows prepared at the pivot optimum. This keeps the pivot amplitude fixed and lowers the index by $0.0000031$ to $0.0001213$. The running changes by at most $0.0000032$ in magnitude. More general scale dependence of the input states remains unconstrained.

For orientation, [Planck 2018](https://arxiv.org/abs/1807.06209) reports $n_s=0.9649\pm0.0042$ for base $\Lambda$CDM using TT, TE, EE, lowE and lensing. That fit assumes a power law. The HDblast calculation uses a massless spectator and a prescribed conversion to curvature power. The metric, fluid, bulk perturbations and their correlations would be needed to interpret the proximity of these numbers. The range above includes every sampled fit regardless of the geometric benchmarks.

## Variation between preparation and crossing

The frozen prescription puts preparation at $N_i=N_*-\ln X$. Evaluating the actual histories at these times for the pivot modes gives

$$
 0.9999813\le H_i/H_*\le1.0000051,\qquad
 0.98517\le\Theta_i/\Theta_*\le0.99367 .
$$

The temperature in Hubble units is therefore about 0.6 to 1.5 percent lower at preparation. This comparison checks the size of the background change before crossing. It gives no error bound on the transfer or its derivatives under time-dependent evolution.

## A separate check on the calibration branch

For this check hold $k=k_*$ and vary the trial length along the crossing equation. Sample 141 equally spaced wall times from 0.1 after the later of shutoff and the turn through $N=19$. The required variance is $S_{\rm req}=2.1\times10^{-9}\,24\pi^2 v^2\ell^2/H^4$. At each trial time the ratio $R_j=S_j/S_{{\rm req},j}$ is a quadratic in the common shear.

For every sampled history and both $X$, trial length increased at each step. The first ratio exceeded $3.3\times10^{10}$ and the last was below $1.9\times10^{-12}$ throughout $0\le\alpha\le1$. We maximized $R_{j+1}-0.8R_j$ at the interval ends and any interior maximum of the quadratic. Every maximum was negative. Recomputing the optimum shear at each trial time also passed the step test. This supports the branch used for the [geometric thresholds](thresholds.csv). Extra crossings between samples or elsewhere are possible.

## Numerical checks

Run `python3 -IB band.py` with NumPy and SciPy. Add `--rows` to print all 120 central estimates. The code uses centered five-point formulas for both derivatives with steps $.2,.1,.05$ in $q$. The largest absolute changes across fixed and reoptimized preparations were

| Refinement | Index | Running |
|---|---:|---:|
| $.2$ to $.1$ | $1.86\times10^{-8}$ | $8.45\times10^{-9}$ |
| $.1$ to $.05$ | $1.17\times10^{-9}$ | $1.04\times10^{-9}$ |

The main calculation uses LSODA with order 80 spectral quadrature. Repeating the histories at $\tau=.001,.00343,.01$ with Radau and order 96, while retaining the tabulated lengths and $C$, changed the finest estimates by less than $8.2\times10^{-10}$. These comparisons test numerical repeatability within the frozen model.
