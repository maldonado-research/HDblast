# Reproduction and sources

[Study](README.md) · [Particle equations](evolution.md) · [Finite test](integral.md) · [Early-time argument](broad.md)

## Standard checks

Work in this study directory with the other research folders beside it. Use Python 3.12 with assertions enabled. The first four scripts use the standard library. The last also requires a C++17 compiler named c++.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB onset.py
python3 -IB broad.py
python3 -IB front.py
python3 -IB check.py
python3 -IB run.py --check
~~~

* [onset.py](onset.py) reconstructs the initial material slope and tests the flight-time formula in fixed geometry. [broad.py](broad.py) checks constants and several inequalities. The analytic assumptions and proofs are in the notes.
* [front.py](front.py) solves the absorbing case using the gravitational mass as an independent variable. It also propagates the leading return ray. [check.py](check.py) verifies the budgets and endpoints against it. The first sampled return in the 8,256-step reflective runs is at 0.2225.
* [run.py](run.py) compiles [streams.cpp](streams.cpp) in a temporary directory, repeats the fit and all 12 runs and compares [paths.csv](paths.csv) and [dust.csv](dust.csv) within absolute tolerance 2 × 10⁻⁹. Use **python3 -B run.py OUTPUT_DIRECTORY --extra** with an existing output directory for a further 16,512-step repeat. The extra rows are separate from the standard checks. For the report use **python3 -B report.py** with Matplotlib in a working copy.

## Rebuilding the wave inputs

The standard calculation checks 1,033 evenly spaced emitter times per [reduced history](signals.csv). The [full summaries](waves.csv) use all 86,697 time samples across nine related simulations. The opening samples are recorded [separately](opening.csv). Use the [SUPPLY environment](../HDBLAST_SUPPLY_20261230/checks.md) with CPU JAX 0.7.2, NumPy 2.3.5 and SciPy 1.17.0 for the optional full wave computation. Keep the older folders in place. From this directory use

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1"
prior=../HDBLAST_SUPPLY_20261230
mix=../HDBLAST_MIXTURE_20261230
out=$(mktemp -d)
python3 -B "$prior/collect_wave.py" "$out/cache" pilot mesh
python3 -B "$mix/refine.py" "$prior" "$out/fine"
for grid in pilot mesh fine
do
    cache="$out/cache"
    if [ "$grid" = fine ]; then cache="$out/fine"; fi
    python3 -B capture.py "$prior" "$cache" "$out/raw" "$grid" disabled centered offset
done
python3 -IB wave.py "$out/raw" "$out"
python3 -IB input.py "$out/raw" "$out/launch.csv"
~~~

The diagnostics reuse the feedback tables saved at the last iteration of each [previous solve](../HDBLAST_MIXTURE_20261230/checks.md). [capture.py](capture.py) checks the solver digest, adds emitter and receiver measurements and repeats that final evolution. The original 39 observables agreed exactly on this platform in all nine histories. The grid sizes are 320, 640 and 1,280 radial cells. Both time and space steps decrease. Different machines may vary in the last digits. [wave.py](wave.py) and [input.py](input.py) perform the reductions. The particle program uses the fine disabled history only.

## Numerical limitations

The first few points near the receiver's returning wave are poorly resolved. Using the first recorded point on each grid to estimate the initial slope gives **2.4765, 2.4789, 2.4800**. The bias persists under refinement. At fixed later times 0.0005 and 0.001, use twice the earlier estimate minus the later estimate to cancel a linear error in time. This gives **2.27163, 2.27179, 2.27174**. Using steps 16 and 32 instead gives **2.27135, 2.27174, 2.27174**. Those windows were inspected during analysis. They are a consistency check on the analytic coefficient. No extrapolation proves the continuum limit.

The endpoint comparison uses chosen boundary materials and a fitted parameter. By contrast the finite inequality requires no particular receiver reflection fraction. Its quoted ratios are numerical estimates. The broad distribution proof uses an asymptotic expansion and weighted inequality. Its ceiling does not constitute a tested finite-time upper bound. No nonlinear oblique particle simulation is included.

## Literature and connections

* [Israel (1966)](https://doi.org/10.1007/BF02710419) gives the thin-shell framework. [Bičák and Hájíček](https://arxiv.org/abs/gr-qc/0308013) study gravitating counterstreams of spherical null dust. [Moschidis](https://arxiv.org/abs/1704.08685) analyzes the radial massless Vlasov system in AdS with a mirror. The moving boundaries and normalization here follow the [HDblast junction equations](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md).
* [Langlois and Sorbo](https://arxiv.org/abs/hep-th/0306281) treat bulk emission and returning gravitons in a five-dimensional cosmological brane model. Their angular transport motivates checking the limitations of radial propagation. Their model has different sources and boundaries.
* [Huneau and Luk](https://arxiv.org/abs/2404.07659) review high-frequency gravity and kinetic limits. A finite-wavelength coherent matter pulse need not have the stress of a positive particle distribution. The current test assumes no high-frequency limit.
* [Shen et al., November 2026 preprint](https://arxiv.org/abs/2611.15318) treat weak null singularities in Einstein–Vlasov solutions. The launch argument here requires a regular initial neighborhood, so singular propagation lies outside its scope.
* A [related Maldonado study](https://doi.org/10.5281/zenodo.25776343) considers different particle distributions with the same gravity in a static setting. Here we use transit between timed boundaries to test information beyond one local stress measurement.

These comparisons supply context and independent methods. No claim of priority or empirical detection is made.
