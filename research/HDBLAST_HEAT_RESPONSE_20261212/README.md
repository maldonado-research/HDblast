# Can a pulse start expansion that lasts?

**A turn can be temporary.** In the five-dimensional shell model, a pulse can push a field up an energy barrier. The energy it stores there can help reverse contraction. We tested what happens when some of the field's energy takes time to become radiation. With one response rate, two different source vibrations produced nearly the same minimum radius. One shell grew by **4.6%** and collapsed again. The other was still expanding at time 5,000.

[One-page chart](brief.pdf) · [Predictions recorded before the runs](https://github.com/maldonado-research/HDblast/commit/b9eb12787b457d249e67b070ccebed1c171fab7f) · [Numerical checks](checks.md) · [Data](results.json) · [Zenodo](https://doi.org/10.5281/zenodo.25130128)

![Two curves separate after similar turns. A table compares 16 cases with and without a heating delay.](comparison.png)

## The prediction that failed

We expected all 16 shells to turn. All 16 sources switched off and all 16 fields crossed the barrier. **Eight shells never turned** under the subsequent model equations. Eight turned, one of those recollapsed and seven were expanding at the late cut. Two of the seven are the instantaneous controls. These are selected simulations, not probabilities. Here and below there is one receiving shell in each run, with identical sources on its two sides.

| Rate in model units | Mixture 0 | Mixture 1 | Test |
|---|---|---|---|
| 0.01, 0.03, 0.1, 0.3 | No turn | No turn | Planned |
| 0.75 | No turn | No turn | Follow-up |
| 0.90, 0.95 | Temporary turn | Temporary turn | Follow-up |
| 1 | Temporary turn | Expanding at 5,000 | Planned |
| 1.05 | Expanding at 5,000 | Expanding at 5,000 | Follow-up |
| 3, 10 | Expanding at 5,000 | Expanding at 5,000 | Planned |
| Instantaneous | Expanding at 5,000 | Expanding at 5,000 | Planned controls |

The follow-up samples were chosen after seeing the split. They show that recollapse also occurs away from the sensitive case. This grid does not identify a unique critical rate or show that outcomes must vary monotonically.

At rate 1, mixture 0 turns at time 6.19 and grows from radius 4.560 to 4.771 before contracting again near time 30.75. Mixture 1 turns at time 6.03 at radius 4.560. It then grows by about 66.85 e-folds through time 5,000. Times use receiver proper time in model units after a common type of cut following source closure. The 32,768-step runs refine this pair. One numerical treatment on the coarsest grid missed the recollapse. [Both treatments](checks.md) give it on all four finer grids.

## What makes a difference?

The previous [autonomous source](../HDBLAST_AUTONOMOUS_SWITCH_20261212/) put energy lost to internal friction straight into radiation. We introduced one intermediate store on the receiving shell. It can return energy to the field. Faster relaxation means a shorter delay. All alternatives give the same friction for steady motion in a static geometry. They respond differently to a moving field and changing radius.

* [Finite-time heat bound](material.md). The calculation adapts a method from the Unified Theory of Everything project. For a short pulse the fraction of instantaneous heating attainable on the same field history is at most of order the **square** of the pulse duration divided by the relaxation time squared.
* [No-turn test](theory.md). Radiation that cannot be taken back puts a lower bound on the energy at every possible smaller radius. We minimize one polynomial to test them all. At rate 0.3, mixture 0, the lower bound crosses zero at time **4.002**. The earlier radius test takes until **8.662**. The conclusion needs no new incoming wave and no reabsorption of the radiation. It allows energy to flow back from the intermediate store.
* [Continued expansion](late.md). The successful late states have more than 99.99% of the material energy in the radiation fluid. A quadratic energy estimate gives sufficient conditions for at least **57.3 more e-folds**, with $H^2$ within 1% of the radiation term $2r$. The saved states meet those conditions numerically. These additional e-folds describe radiation domination, distinct from accelerated inflation.

## What can we compare with the sky?

The [plan](plan.md) also asked whether a closed shell can grow large enough relative to its radiation content. For the assumed scale of 50 micrometers and specified thermal and entropy history the threshold is $a r^{1/4}\ge 1.5193\times10^{15}$, rounded. All seven planned runs still expanding at time 5,000 pass, even counting only the radiation already present. The smallest value is about $5.29\times10^{27}$, from mixture 1 at rate 1. Converting all remaining matter at that instant would not change the pass count. The prediction of success for **both** mixtures at rate 1 fails because one recollapses. At rate 0.01 neither reaches the proposed late expanding state, so neither yields a late curvature estimate.

This is a [conditional size check](scales.md). A radiation fluid does not tell us which particles exist or whether they reach equilibrium. The expansion rate today, scale and effective particle counts are assumptions. The [observational comparison](context.md) has no fitted likelihood here. No simulated event establishes that our Big Bang was caused by a higher-dimensional blast.

The next discriminating test is to derive the rate and pressure from a specified material interaction, including whether the radiation can return energy. That would determine which rows a physical source could occupy and whether the no-turn test still applies.

## Reproduce

On Linux use Python 3.12, GNU patch, NumPy 2.3.5 and SciPy 1.17.0. The [workflow](../../.github/workflows/heat-response.yml) specifies pinned wheels and the sparse files. Run from this folder in the repository or the extracted archive.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -I -B scales.py
python -I -B late.py
python -I -B verify.py
python -I -B kernel.py
python -I -B verify.py 8192-0-1 8192-1-1
python -I -B study.py /tmp/heat-runs /tmp/heat-results.json --workers 4
~~~

The last command recomputes 68 pulse histories, both constraint projections and 28 [second-solver checks](replay.md). Use a fresh output directory. The optional `--reuse` flag trusts existing files there. [verify.py](verify.py) with no arguments checks the saved records, the old controls and the exact bounds. Additional arguments select fresh runs by steps, mixture and rate. The workflow reruns a subset. [figure.py](figure.py) also uses Matplotlib 3.10.8. The [data](results.json) use `null` for the instantaneous rate. Detailed event records use the fixed initial $H$ projection and are included from 8,192 steps onward.
