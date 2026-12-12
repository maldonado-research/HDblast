# Can a small patch reveal an echo?

**Yes for a family of smooth patches with a fixed spatial pattern.** In the [follow-up with spreading](../HDBLAST_SPREADING_TENSOR_20261212/), none of the 47 standard sizes kept the distinction throughout the same window.

In this simulation a wave reflects inside an emitting shell. A fixed end reverses the wave’s sign and a free end preserves it. We looked for the difference in how a second shell changes shape.

The [earlier test](../HDBLAST_TENSOR_BAND_20261212/) selected 49 ripple sizes. When we included the rest of the pattern, a wide patch made **both** signals fade at the original time. A search suggested a later time. We [recorded a prediction](https://github.com/maldonado-research/HDblast/blob/a5982e1dfea88adbfa1e5615c194fc60ba10c800/research/HDBLAST_LOCAL_TENSOR_20261212/plan.md) and tested 23 new patch sizes. At each size the full pattern grew with a fixed end and faded with a free end throughout the later window on the computed curves.

**A counterexample limits the conclusion.** Reversing the contribution of one of two concentric patches can make both signals grow. The model still has to explain the direction, strength and timing of the stress. A spherical pulse alone produces no linear tensor signal from zero tensor data. The receiving shell remains in contraction. This calculation neither produces a hot Big Bang nor compares with astronomical observations.

[Two-page brief](brief.pdf) · [What we tested](plan.md) · [Source bound](concentration.md) · [Pressure test](budget.md) · [Numerical checks](checks.md) · [Second solver](null.md) · [Research context](context.md) · [Zenodo edition](https://doi.org/10.5281/zenodo.25128437)

![At the earlier time both colors fall below zero for large patches. At the later time fixed-end bars are positive and free-end bars are negative at every tested radius.](windows.png)

The chart uses 4,096 steps. Each bar combines the two channel lengths over one closed time window. Horizontal offsets separate the colors at a common radius. Only the 47 standard profiles are shown. These are model angles on a three-sphere, not sky multipoles.

## Why change the test?

A single event at launch has [limited time to organize a pattern](../HDBLAST_TENSOR_BAND_20261212/causality.md). We used the conditional outer limit of 0.00146 radians as a cap radius. Such a limit is a necessary constraint. It does not show that a disturbance can fill this cap or coordinate two opposite sources. Here we prescribe the same small patch on both mirrored donors and keep it fixed in their material coordinates.

* **A limit for all shapes.** For a transverse, trace-free (TT) stress confined to that cap, the best possible fraction of its integrated squared strength in orders 1000–1048 is between **9.45118018 and 9.45118408 parts per million**. The [angular decomposition](parity.md), [rational bounds](concentration.md) and [finite-element check](fem.md) include both polarizations in the bound. The finite-element check treats the maximizing sector. Compact support must hold for the TT stress itself, with zero divergence through the edge. For a [general local trace-free stress](bound.md), a weaker upper bound is 1.361% of the original squared strength.
* **A material constraint.** Using the [joint pressure test](budget.md) adapted from the Unified Theory of Everything project, even counting all the donor energy in the stress budget gives a band coefficient norm below 0.00007244 for a fixed compact TT pattern on the four sampled histories. This is less than 7.244% of the old illustrative 0.001. That reference amplitude was never a required signal. The squared concentration and coefficient bounds measure neither radiation efficiency nor experimental sensitivity.
* **A concrete pattern.** A [smooth patch](smooth.md) of radius 0.00146 puts about 3.98 parts per million in that band. Its largest squared coefficient through order 65536 occurs at order 4376. It passes the old test when restricted to the selected orders. Its wider spectrum changes the answer at the receiver.

## What changed at the receiver?

Use the [earlier launch and wave equations](../HDBLAST_TENSOR_ECHO_20261212/) unchanged. With $H_\ell$ the unit response and $c_\ell$ the signed coefficients of a normalized spatial profile in the same axial direction, let $\mathcal D^2=\sum_\ell c_\ell^2 H_\ell^2$. This measures the integrated squared fractional distortion of the receiving three-sphere after removing an overall coupling and the factor of two in the metric. It is a global norm. It need not match what one observer sees. The plotted rate is

$$
g=\frac{d\log\mathcal D}{d\tau}
=\frac{\sum_\ell c_\ell^2 H_\ell\dot H_\ell}{\sum_\ell c_\ell^2 H_\ell^2}.
$$

Here $\tau$ is receiver proper time from first light in model units. The sign is independent of the nonzero overall coupling in linear theory. Unit normalization expresses a response coefficient. The physical coupling must be small enough to obey the stress budget.

| Test | Receiver time | Fixed end | Free end |
|---|---|---|---|
| Original 49 orders | 0.01375 ±1% | Fades | Grows |
| Full smooth patch, radius 0.00100 | 0.01375 ±1% | Fades | Grows |
| Full smooth patch, radius 0.00146 | 0.01375 ±1% | Fades | Fades |
| All 23 new radii, tested separately | 0.01630 ±1% | Grows | Fades |
| Any nonzero, nonnegative aligned mixture of the 53 tested profiles | 0.01630 ±1% | Grows | Fades |
| Difference of unit profiles at 0.00100 and 0.00146 | 0.01630 ±1% | Grows | Grows |

The later window was selected on pilot simulations. The 23 additional radii are neighboring deterministic tests. There are no independent sky measurements here and no statistical significance in sigma. “Full” denotes a numerical estimate of the unfiltered sum with a finite cutoff. [The sampling identity](sampling.md) explains why a subset of angular orders works, conditional on causal and regularity assumptions. [The checks](checks.md) distinguish errors in the smallest ripples from changes of the weighted result. All interval signs are numerical statements about interpolated solutions.

The strongest next test would start from a localized dynamical material perturbation, evolve its support, and debit the energy it gives to the wave. In particular, does the stress it produces maintain the same orientation or develop opposite contributions like the counterexample? The answer would decide whether the later timing test has predictive value beyond the prescribed shapes.

## Reproduce

Use Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and GNU patch. The [workflow](../../.github/workflows/local-tensor.yml) lists the sparse inputs and wheel hashes. From this folder in the repository or the extracted study archive, run

~~~sh
export OPENBLAS_NUM_THREADS=1
python -I -B verify.py math
python -I -B verify.py null
for steps in 2048 4096 8192; do
  for law in 0 1; do
    for sign in -1 1; do
      python -I -B verify.py "$steps" "$law" "$sign" || exit 1
    done
  done
done
~~~

The automated checks rerun the two planned resolutions and read the higher-resolution record. The 8,192-step command reruns the extra refinement. To generate tables directly, give [propagate.py](propagate.py) the same three numbers followed by an output path of the form `$work/$steps-$law-$sign.npz` (one per case). Run `python -I -B response.py "$work" "$steps" "$work/table.json"` after all four histories for that grid are ready. [figures.py](figures.py) regenerates the chart and brief with Matplotlib 3.10.8. No credentials or network access are needed for the computations once the package and dependencies are present.
