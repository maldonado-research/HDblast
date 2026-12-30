# Does the timing score generalize?

[Study](README.md) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#active) · [Calculations](score.py) · [Scores](score.csv) · [Crossings](crossings.csv) · [Paired contrast](gap.csv)

The [preceding study](https://doi.org/10.5281/zenodo.25743776) added a fourth level in free vacuum at release. An exploratory score chosen on its four grids separated the drives, the switch control and free vacuum over $0\le d\le0.16$ for a common delay $d$. Its [two-period supplement](https://zenodo.org/records/25743776/files/HDBLAST_FOURTH_LEVEL_20261229.tar.xz?download=1) suggested freezing the weights. Here the fourth multiplet participates from the joint ground through release. The frequencies, spring, two durations, weak-limit conventions and weights are held fixed. This is a transfer test across model choices. These numerical grids are refinements of a model, not independent observations.

## Keep the weights

In separate trials with duration $T=0.15$ and $0.20$, apply a weak normal-ordered quartic with normalized profile $(8/3)\sin^4(\pi x)$ in scaled time $x$. Use $C_T$ for the [joint odd probability](odd.md) divided by nominal area squared as area tends to zero. Use $L_T$ for the [change in mean free field energy](work.md) divided by nominal area in the same limit. The sensor does not project onto initial energy. The historical score in dimensionless conformal units is

$$
 S(d)=0.575 C_{0.15}(d)+L_{0.15}(d)-0.330 C_{0.20}(d)-0.800 L_{0.20}(d).
$$

The [auxiliary wall](budget.md) allows $0\le d\le0.15$ for either duration. Use this interval for crossings and the older, slightly wider interval $[0,0.16]$ for conservative bounds.

| Preparation on wide | $C_{0.15}(0)$ | $L_{0.15}(0)$ | $C_{0.20}(0)$ | $L_{0.20}(0)$ | $S(0)$ |
|---|---:|---:|---:|---:|---:|
| Centered | 42.224 | 36.859 | 67.662 | −35.883 | 67.516 |
| Control | 54.458 | −7.177 | 105.003 | −141.986 | 103.074 |
| Offset | 71.802 | −14.420 | 127.745 | −164.680 | 116.454 |

Previously, at zero delay and period 0.20, only the offset state returned energy to first order. Now all three do on wide. For the centered preparation the sign reverses on every tested grid relative to the previous positive result. Other signs are sensitive to basis choice. In particular $L_{0.15}(0)$ of the control ranges from about −7.18 to +26.74.

**Even exactly synchronized trials can coincide.** On wide, centered and offset give 26.61173 at $d=0.07714647$. Centered and control give 33.39037 at $d=0.06699443$. The historical vacuum gives 22.043095 independently of delay. Each of the three preparations crosses that value on every grid. The [table](crossings.csv) stores a sign-changing bracket for each reported crossing and a bisection estimate. The series are continuous. A missing row alone does not exclude a root. These examples refute classification by the scalar score. A [separate test](readout.md) checks what can be recovered by retaining individual readings.

## Match one mean energy

A second test mixes each released field density $\rho_j$ with free vacuum to reach mean field excitation 8. All saved energies $E_j$ exceed 8. The same mixture must be used for each duration. For these leading coefficients both expectation values are linear in the initial density, so

$$
 \rho'_j=(8/E_j)\rho_j+(1-8/E_j)|0\rangle\langle0|,\quad
 S'_j=S_{\rm vac}+\frac8{E_j}(S_j-S_{\rm vac}).
$$

This changes the ensemble after release. It does not model a weaker incoming pulse or reproduce the full energy distribution. The number 8 was chosen after inspecting energies. Any common positive target below the minimum preserves the roots of pairwise score differences by scaling them all equally. The centered and offset scores still cross on all six grids. On wide the equal-mean crossing moves to $d=0.05796961$, score 33.41094.

One narrower test survives on these inputs. Compare offset to **its own grid's** control, with the two preparations and both trials synchronized. The equal-mean difference $S'_{\rm offset}-S'_{\rm control}$ exceeds 0.117 on all six grids over $[0,0.16]$. On wide the lower estimate is 0.7535. A common delay change for both control trials alone by $\delta$ costs at most $4900|\delta|$ in this bound when all delays remain in range. If the two measured normalized scores each have absolute error $\epsilon$, a sufficient test is $4900|\delta|+2\epsilon<0.117$. This conditional contrast was identified after looking at these data. It requires a matched control and warrants a fresh test with more levels.

## Numerical checks

For a real Fourier series $f(d)=\sum_k z_k e^{ikd}$, linear interpolation on a cell of length $h$ has error at most $h^2\sum k^2|z_k|/8$. The [code](score.py) uses 512 equal cells and combines the terms **before** bounding the difference. The delay sensitivity uses $\sum |k z_k|$. These calculus bounds apply to exact series. The coefficients and grid values use floating point. Time integration, radial truncation and finite-probe errors lie outside these interpolation estimates. The [entanglement bounds](pairs.md) use separate rational tests.
