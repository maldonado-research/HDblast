# Which grid determines the apparent bounce?

The original two-mode emitter run contracted and then bounced at shell proper time 2.090142 on a grid that switched from 24 to 6 radial cells. Doubling both cell counts gave contraction through the smaller-radius cutoff. We changed each cell count separately. All four runs reached the common comparison time of 2.15 with the original physical equations, source preparation, remeshing time of 0.08 and stopping conditions. [Parent source calculation](../../HDBLAST_POLARIZATION_EMITTER_20261203/live/)

| Early cells | Late cells | Shell radius at 2.15 | Expansion rate $H$ at 2.15 | Wall field $\phi$ at 2.15 | First bounce by 2.15 |
|---:|---:|---:|---:|---:|---:|
| 24 | 6  | 1.707523 | +0.004635 | 0.245735 | 2.090143 |
| 24 | 12 | 1.627884 | −0.055175 | 0.256796 | none |
| 48 | 6  | 1.707454 | +0.004593 | 0.245750 | 2.090524 |
| 48 | 12 | 1.627809 | −0.055228 | 0.256813 | none |

With either early grid, switching from 6 to 12 late cells lowered $H(2.15)$ by about 0.0598 and reversed its sign. Changing the early grid alone changed $H(2.15)$ by at most 0.000054. The two late-grid choices also gave different cumulative energy arriving at the wall by 2.15, about 1.376 with 6 cells and 1.441 with 12. The choice of grid from 0.08 onward accounts for the expansion-versus-contraction difference across these combinations. Interpolation onto that grid and subsequent propagation both change in this test. Their individual contributions remain unresolved.

## Time steps and checks

The early Courant factors were $0.04 N_{\rm early}/48$, and the late factors were $0.04 N_{\rm late}/12$. The resulting radial time-step ceilings were identical across the four runs, $1.6667\times10^{-6}$ early and $6.6667\times10^{-6}$ late. The inherited adaptive caps continue to shorten some steps. At shell proper time 0.04 we interpolated between adjacent accepted states. At 0.08 we recorded the accepted shell state just before transferring the bulk fields. Both checkpoints agreed exactly for the two runs with each given early grid. The two early grids gave $H=-0.14744978$ and $-0.14745707$ at the transfer.

A fifth calculation used the original 24-to-6 grid and its original Courant factor of 0.04 in both phases. It reproduced the archived bounce time 2.090142107820247. Halving both radial time-step ceilings on this grid changed $H(2.15)$ by $4.29\times10^{-8}$. The largest recorded source energy residual across all five calculations was below $9.7\times10^{-10}$. These finite-time comparisons identify the numerically sensitive part of the evolution. A continuum claim about a bounce requires further evidence.

Reproduce from this directory with Python, NumPy, SciPy and a C++17 compiler.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B run.py --jobs 2 \
  --output /tmp/hdblast-remesh-results.json
```

[All five runs and numerical diagnostics](results.json) · [Solver instrumentation](run.py)
