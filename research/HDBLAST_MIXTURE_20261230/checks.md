# Reproduction and sources

[Study](README.md) · [Wave dynamics](../HDBLAST_SUPPLY_20261230/checks.md) · [Derivative conventions](radial.md)

## Standard checks

Use Python 3.12 with assertions enabled. Keep the sibling research folders in place. Run from this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB minimum.py
python3 -IB exchange.py
python3 -IB transport.py
python3 -IB compatibility.py
~~~

The first two scripts check the [local match](local.md) and [wall flux budgets](exchange.md) directly from earlier data. The last two use [jets.csv](jets.csv), which records scalar field values, derivatives and shell data in solver order for six histories. Each block of four gives the two real components at eigenvalue 63, then the two at 35. The entries dv and dn are wall proper-time derivatives. The three final columns are estimates of the outward derivative of one third of the trace. The tests include rational comparisons on recorded decimal values and floating-point integration of the rapidity equation. The latter is checked with a second step size. Numerical error in the original fields remains.

## Regenerating the fields

Use the [preceding environment](../HDBLAST_SUPPLY_20261230/checks.md) with CPU JAX 0.7.2, NumPy 2.3.5 and SciPy 1.17.0. Run from a working copy. These commands repeat the coupled source and boundary iteration. The dynamics include tension, both sides of the receiver, mass evolution, radiation exchange, pressure work and the finite quantum source.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1"
prior=../HDBLAST_SUPPLY_20261230
out=$(mktemp -d)
python3 -B "$prior/collect_wave.py" "$out/cache" pilot mesh
python3 -IB early.py "$out/cache"
python3 -B launch_curve.py "$out/cache"
python3 -B profiles.py "$prior" "$out/cache" "$out/raw"
python3 -IB radial.py "$out/raw" --stress "$prior/stress.csv" --summary "$out/radial.csv"
python3 -IB compare_compatibility.py "$out/raw"
python3 -B jets.py "$out/raw" "$out/jets.csv"
python3 -IB compatibility.py "$out/jets.csv"
python3 -B refine.py "$prior" "$out/fine"
python3 -B fine.py "$out/fine"
~~~

The [profile replay](profiles.py) checks the solver hash and compares all 39 original columns, including wall stress and work diagnostics. The [finer run](refine.py) extends the grid-size assertion to 1,280 cells and repeats the full feedback calculation. The emitter time step halves with each doubling of the grid. The same quantum truncation, time table and source family are used. [fine.py](fine.py) checks the launch, computes the drift bounds and verifies the quadratic on newly generated rows. The 1,280-cell run was chosen after seeing the first two grids. Only the summary is stored for this third grid. None of the runs constituted a blind observational test.

The original replay reproduced the two-grid jets and radial summary byte for byte on the same platform. For other environments compare observables and signs as well as files. To repeat the transport check on new inputs, replace jets.csv in a working copy and run transport.py. To regenerate charts from the archived data run **python3 -B report.py** with Matplotlib 3.10.8. The early plot uses the disabled drive and subsamples the coarse markers. The first plot uses the centered 640-cell drive. All units follow the earlier AdS convention.

## Interpretation and literature

* [Israel (1966)](https://doi.org/10.1007/BF02710419) gives the junction framework. The implemented signs and normalizations follow [the two-boundary model](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md).
* [Maeda and Martínez](https://arxiv.org/abs/1810.02487) discuss equivalent energy conditions in arbitrary dimensions. [Harada and Maeda](https://arxiv.org/abs/gr-qc/0311014) analyze the scalar and stiff-fluid relation in self-similar problems. One timelike scalar gradient can represent a stiff fluid. A set of fields with angular structure need not have that property.
* [Krongos and Torre](https://arxiv.org/abs/1503.06311) develop geometric characterization tests for matter sources. [Kostov](https://arxiv.org/abs/0811.0578) studies two non-comoving stiff fluids. The single-fluid assumption in the transport calculation matters.
* [Moschidis](https://arxiv.org/abs/1812.04274) treats the spherical Einstein–massless Vlasov initial-boundary problem. [Ben-Dayan et al. (December 2026 preprint)](https://arxiv.org/abs/2612.13982) construct static photon shells with a cosmological constant. Neither provides the moving, exchanging boundary required here.
* The [related Maldonado study](https://doi.org/10.5281/zenodo.25776343) gives distinct collisionless distributions with identical gravity in a static four-dimensional setting. It motivates the distinction between matching moments and determining a distribution. Its solutions are not initial data for this model.

The transport and compatibility calculations are presented for reproduction. No priority or cosmological detection is claimed.
