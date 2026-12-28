# Reproduce the activation and field tests

Run from this folder with assertions enabled. Keep [the source](../HDBLAST_AUTONOMOUS_SOURCE_20261228/README.md), [surface](../HDBLAST_SURFACE_FIELD_20261228/README.md) and [expansion](../HDBLAST_INDUCED_EXPANSION_20261228/README.md) studies next to it. All trajectories are synthetic.

## Stored calculations

The first seven checks use the Python 3.12 standard library. Next come three NumPy checks and two independent numerical integrations using NumPy and SciPy. The two integrations can take several minutes.

~~~sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB algebra.py
python3 -IB support.py
python3 -IB counts.py
python3 -IB count_check.py
python3 -IB phase_control.py
python3 -IB single_mode.py
python3 -IB audit.py
python3 -IB decision.py
python3 -IB witness.py
python3 -IB phase_verify.py
python3 -IB switch.py
python3 -IB outgoing.py
~~~

* [Algebra](algebra.py) checks the normalization, characteristic function, ladder moments, sums, positivity and activation series. [Support](support.py) tests necessary positive moment matrices with exact arithmetic on the supplied decimals. [Counting](counts.md) includes direct enumeration and high-precision convolution. A [redistribution experiment](single_mode.md) computes four oscillator count laws and a rate benchmark.
* [Audit](audit.py) recomputes 60 responses using 19,968 level derivatives. It checks physical state perturbations, independent grid comparisons, paired energy, fold scaling, event lists and decision margins. [Moments](moments.csv) uses active for the sum of the active lengths in radius. For minimum it uses the depth at the stationary point. E is the final excitation energy. The first crossing's tiny reported sd is numerical residue. Its exact incoming vacuum response in this model vanishes and its standardized moments are undefined.
* [Phase analysis](phase.md) uses 28 model pairs. The [Fourier check](phase_verify.md) independently diagonalizes the energy blocks and changes the clocks in 16 equal-threshold cases. Four scores agree within 1.5 × 10⁻¹³. [Witness](witness.py) checks 128 choices of measurement and numerical settings.
* [Independent evolution](switch.md) checks four events by default. Add --full to switch.py for the 56 events, 18 derivative comparisons and two tangencies. The full comparison used saved intermediate integrations. [Outgoing](outgoing.py) regenerates all eight free spectra and checks the times available for reactions. It uses the earlier NumPy equations. It shares model inputs with the JAX solver.

## Full coupled calculations

Use a working copy. The following commands regenerate tables and the report, overwriting the corresponding supplied files. Compare to a pristine copy before using regenerated values. Tested with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, JAX and jaxlib 0.7.2 on CPU in 64-bit mode and Matplotlib 3.10.8. Install these into an isolated environment. Use the settings below and run sequentially when memory is limited.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
mkdir -p scratch
python3 -IB paths.py 320 512 BA scratch
python3 -IB paths.py 640 512 BA scratch
python3 -IB grazing.py 320 512 1 scratch --full
for params in '320 128 1' '320 256 1' '160 512 1' '640 512 1' '320 512 2' '320 1024 2'
do
    python3 -IB grazing.py $params scratch
done
python3 -IB adjoint.py 320 512 1 scratch B_fold B_nominal B_middle B_lower B_upper A_nominal
python3 -IB adjoint.py 320 128 1 scratch B_fold B_nominal B_middle
python3 -IB adjoint.py 320 256 1 scratch B_fold B_nominal
python3 -IB adjoint.py 640 512 1 scratch B_fold B_nominal B_middle
python3 -IB probes.py scratch
for params in '320 512 1' '640 512 1' '320 256 1' '320 512 2'
do
    python3 -IB phases.py $params scratch
done
python3 -IB reduce.py scratch
python3 -IB decision.py scratch --write
python3 -IB witness.py scratch --write
python3 -IB audit.py
python3 -IB brief.py
~~~

[History](history.py) uses the previous inverse-radius gravitational evolution and fourth-order Runge–Kutta integrator. The number of steps per 0.001 emitter time is cells/40, with at least 40 after 0.18 for A. The last integer argument before scratch in three-parameter runs multiplies the step count. Intermediate stages check regularity and the outward branch. Each level now also carries an optional initial occupation. Its incoming energy and subsequent subtraction follow [theory.md](theory.md). The vacuum path tables and some tangencies were first generated with the identical zero-occupation specialization. Comparisons use tolerances since arithmetic order and root locations vary across platforms. Sensitivity to the grid and the level cutoff is larger than the printed rounding.

[Grazing](grazing.py) retains the emitter clock, differentiates the proper-time and radius interpolants and solves for the moving stationary point. [Adjoint](adjoint.py) holds the baseline interpolation step fixed and applies the event derivative to its Hermite value and endpoint slopes before reverse differentiation of the entire trajectory. A minimum uses the envelope derivative. The saved derivatives use unscaled initial occupation per copy and squeeze coordinates scaled by level. [Probes](probes.py) tests signed level-ten squeezes with centered differences and levels ten and 200 with second-order one-sided number differences. The [data reduction](reduce.py) records the unrounded real derivatives separately from their moment reductions. The signed lift is a diagnostic. Its [loss of positivity](support.md) prevents a physical probability interpretation near the fold.

## Sources and scope

The literature search focused on ideas that change a calculation or interpretation. These are links to original work and a review. Recent arXiv entries are preprints. The cited abstracts informed the comparisons. They do not validate the HDblast assumptions.

* [Hu, Kang and Matacz](https://arxiv.org/abs/gr-qc/9312014) study initial-state dependence and squeezed particle statistics. [Li, Fu and Liu](https://arxiv.org/abs/2612.03284) compare pair complexity and occupation for Gaussian states in prescribed backgrounds. The occupation can be redundant with another number diagnostic. The phase test here keeps the complex overlap.
* [Bartlett, Rudolph and Spekkens](https://arxiv.org/abs/quant-ph/0610030) review quantum reference frames and superselection. [Montanaro](https://arxiv.org/abs/0711.2012) discusses state discrimination. We give the two-state block calculation explicitly and compare with a count-only ceiling.
* [Fewster and Ford](https://arxiv.org/abs/1508.02359) study distributions of quadratic stress observables. Their time-averaged stress tensor differs from our finite round-mode response. We use a finite oscillator derivation and test its physical support.
* [Anandan and Aharonov](https://doi.org/10.1103/PhysRevLett.65.1697) give the geometric basis for the speed inequality. [Ćwikliński](https://arxiv.org/abs/2612.03620) studies subsystem thermalization in energy-preserving fermionic models with an initially thermal bath. Our global constraint does not decide that subsystem question.
* [Costa and Kim](https://arxiv.org/abs/2602.10215) illustrate the dependence of scalar production on reheating histories. Their cosmological parameters are not imported here. [Simpson](https://arxiv.org/abs/2602.22797) addresses grazing in impact dynamics. The present square root follows from a local minimum with no mechanical impact.

The immediate next calculation is to specify interactions and follow reduced mode states, including the loss of phases and energy exchanged with other degrees of freedom. Thermal equilibrium of a visible sector would require a microscopic coupling and kinetic checks against expansion. The present thresholds and numerical energies have no established calibration to early-Universe temperatures.
