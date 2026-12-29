# Reproduction and research context

## Verification

From this directory run the following with assertions enabled. The first four commands need only a checksum utility and the Python standard library. Additional scripts use NumPy and SciPy. The plotted report uses Matplotlib. The tested environment had Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB audit.py
python3 -IB balance.py
python3 -IB budget.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -IB forks.py
python3 -IB transfer.py
python3 -IB probe.py
python3 -IB noise.py
python3 -IB spectrum.py
~~~

The [audit](audit.py) ties the tables together, including the junction equation, signs, mode energies and phase comparisons. [Rational checks](balance.py) test local equations and onset powers. [Energy bounds](budget.py) use the saved decimal states. The other scripts recompute the evolution after release, power bounds, detector responses, energy fluctuations and the independent spectrum approximation. Append **--write** to each table generator to rebuild its CSV in a working copy. Rebuild forks before probe. Regenerating the input coordinates can alter last digits in certificates, so keep the original directory for comparison.

## Full shell simulation

Use the cumulative [research tree](../) with [surface.py](../HDBLAST_SURFACE_FIELD_20261228/surface.py) and its adjacent dependencies. The [engine](engine.py) extends the [earlier characteristic evolution](../HDBLAST_ACTIVATION_20261228/history.py) with the [pump, pressures and transfers](action.md). Install the numerical dependencies above plus CPU JAX and jaxlib 0.7.2. Run the following to compare against the stored tables. The optional report rebuild writes pump.pdf.

~~~sh
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -B launch.py
python3 -IB brief.py
~~~

The solver enables double precision. Use **launch.py --write** only to replace the four launch tables. Each run starts at receiving radius 2 with zero pump, vacuum and the original emitting shell prescription. A and B have spring and orientation seed $(0,3.16\times10^{-9})$ and $(200,10^{-12})$. The threshold is 0.0055. The nonzero offset is one. These are dimensionless test choices. A coarse exploratory scan motivated the four couplings and the release slice. There was no statistical sampling or observational fit.

The characteristic grid is uniform in scaled inverse radius. Classical RK4 advances in emitter time to 0.4. Each interval of 0.001 has cells/40 steps, with at least 40 per interval for A after time 0.18. The solver checks branch and regularity margins at all internal stages and increasing radius at accepted endpoints. The receiver reaches radius 4 before the run ends. Eight-point local interpolation in radius gives the quoted slices. The off column is the first accepted point after the last positive threshold argument through radius 4. It is a sampled diagnostic. Every nonzero-offset trajectory has off below 3.008. Our unforced analysis assumes no unresolved reactivation. Small interpolation excursions near zero in the display tracks have no physical interpretation.

* [runs.csv](runs.csv) has 32 main histories, four zero-offset or zero-coupling controls and 20 comparisons with the radius in the interaction fixed at 2.5. The latter include zero coupling. The base mesh has 320 cells and 256 levels. Low and high change only the cutoff to 128 and 512. Fine doubles cells to 640 with corresponding time refinement. The fixed interaction uses base and fine. No independent time-only convergence order is inferred.
* [tracks.csv](tracks.csv) samples 22 base runs every 0.01 in radius from 2.02 to 4. The X column is threshold excess. Lowercase x denotes the pump coordinate. Time is accumulated conformal time. The inward and outward columns are positive parts of proper trace work. The pdv column integrates pressure work. All three omit the overall weight. Wtrace and Wr are signed conformal work. The accumulated positive and negative parts of quantum power are Jplus and Jminus.
* [start.csv](start.csv) and [modes.csv](modes.csv) give 32 sets of common initial data at radius 3.05. The eta column is the remaining conformal time to radius 4. Each level has multiplicity $n^2$. The mode table stores one free-basis complex coordinate per level. Post-drive comparisons use the same $H$ and geometry within each run.

Maximum absolute residuals through the accepted point bracketing radius 4 are below $9.2\times10^{-7}$ for expansion, $1.29\times10^{-4}$ for bulk mass, $1.48\times10^{-10}$ for total wall work, $8.3\times10^{-12}$ for quantum work, $1.45\times10^{-7}$ for added conformal energy and $6.41\times10^{-8}$ for added proper energy. These compare separately integrated balances. On raising the main cutoff from 256 to 512, changes in either endpoint energy stay below 0.000075. Doubling the radial mesh at 256 changes either by less than 0.000008 for both laws. Such comparisons do not bound all numerical errors. For instance, the small A versus B energy difference at strong coupling is below some mesh shifts.

## Links to primary research

These works motivate tests and methodological cautions. They do not supply HDblast parameters or evidence of a higher-dimensional event.

- [Anderson et al.](https://arxiv.org/abs/0801.0730) solve coupled field and backreaction equations in a preheating model with a large number of fields. [Their validity study](https://arxiv.org/abs/1211.0247) discusses when a semiclassical treatment may fail. The single real field here lacks a large-species justification.
- [Van Dissel and Zahariade](https://arxiv.org/abs/2411.19825) compare semiclassical backreaction prescriptions. [Thakur and Nandy](https://arxiv.org/abs/2604.23224) examine resonance numerically in quartic preheating. The present brief finite pulse does not identify a Floquet band.
- [Wilkinson and Louko](https://arxiv.org/abs/2407.11860) study finite-time detector responses in a compact expanding geometry. Their spacetime and state differ. A detector gap and a switching window are part of a prediction.
- [Wadood et al.](https://arxiv.org/abs/2611.03943) examine quantized pumps and measurement in optical sensing. The analogy motivates keeping track of pump correlations. Their optical Hamiltonian and measurement do not enter this calculation.

The author's [tidal response](https://github.com/maldonado-research/unified-theory-of-everything) and [horizon response](https://github.com/maldonado-research/black-holes-hrf) studies motivate comparing a local signal with a global energy constraint and using identical observation windows. No response coefficients are imported across those models.
