# Can an echo change the peak of a tensor wave?

**Yes, in this model if the source exerts a directional stress.** A wave reflects inside the source. With a fixed reflecting end, a small distortion on the receiving shell was already fading at the chosen time. With a free end it was still growing. Both ends reflect the full incident power. They return the wave with opposite signs.

**The spherical pulse alone gives zero classical tensor signal from zero tensor data.** The new ingredient is a small difference between stresses in different directions along the source. Its time dependence follows the energy stored in the internal wave. Its pattern and strength are assumptions. The shell represents a possible universe and remains in contraction over this test. No detector or sky data enter the calculation.

[Two-page brief](brief.pdf) · [Predictions recorded before the four comparisons](https://github.com/maldonado-research/HDblast/commit/d64cbd0d36eba962dd2fbcad3ee58851b98bc710) · [Model for the stress](source.md) · [Wave equations](equations.md) · [Second method](radial/) · [Related research](literature.md) · [Zenodo edition](https://doi.org/10.5281/zenodo.25114652)

![At angular order 1024 the fixed-end distortion peaks earlier. All four new comparisons have opposite rates at time 0.01375.](response.png)

## What we tested

The [switch study](../HDBLAST_AUTONOMOUS_SWITCH_20261212/short.md) evolves two identical sources on either side of a moving shell in five dimensions. Radial radiation can cross the gap in both directions, changing the motion and gravitational field. Each source also has a short **internal** channel. The echo at issue here is a reflection inside that channel. An internal echo and a return across the gap have different travel times.

We use mixture −1.134765625, switch budget 0.002, feedback sign +1, initial channel length 0.0015 and the same comparison cut at twice the nominal switch time. The [pressure test](../HDBLAST_DONOR_PRESSURE_20261212/) supplies two choices for how the channel responds to a change in radius. In one it keeps its length. In the other it stretches with the radius and exerts isotropic pressure. The [TOE first-echo study](https://doi.org/10.5281/zenodo.25113578) motivates accounting for the return sign and the work done by a change in length. Its reflector is on the receiving shell. We put a reflector inside each emitter.

We add a transverse, trace-free pattern on the three-sphere of each emitter. A higher angular order $\ell$ describes finer variation along the sphere. This is a spatial harmonic of the model. Mapping it to a sky multipole or a frequency in hertz would require a cosmological evolution and projection. The emitted tensor response travels through the changing gap and scatters in the region inside the source. The receiver has no prescribed directional stress.

## Predictions and outcomes

We first looked at orders 2, 256 and 1024 with constant channel length. Order 1024 showed a peak-time shift. We then [specified](prediction.md) two tests for orders 1000 and 1048 with both material laws. We chose the time and nearby orders after seeing the pilot. Each row tests a pair of simulations.

* The derivative of the receiver distortion should be negative with a fixed end and positive with a free end at receiver time 0.01375.
* The largest amplitude between times 0.012 and 0.016 should occur at least 0.0004 earlier with a fixed end.

Time is receiver proper time in model units from first light. Each rate below is $10^6\,\partial_\tau H_{T,w}$ per unit infinitesimal coupling in the same basis. A positive rate means a growing distortion here because the amplitudes at this time are positive. The table uses 4,096 steps.

| Channel | Order | Fixed rate | Free rate | Fixed peak time | Free peak time | Time difference |
|---|---:|---:|---:|---:|---:|---:|
| Constant | 1000 | −7.609 | +9.907 | 0.01337949 | 0.01464179 | 0.00126230 |
| Constant | 1048 | −12.900 | +4.561 | 0.01329521 | 0.01399015 | 0.00069494 |
| Stretches | 1000 | −7.571 | +10.053 | 0.01337594 | 0.01464476 | 0.00126882 |
| Stretches | 1048 | −12.863 | +4.706 | 0.01329190 | 0.01399741 | 0.00070552 |

All four pairs passed both tests at 2,048 and 4,096 steps in two propagation codes. An extra 8,192-step null calculation gave a minimum separation of 0.00069488. These cases share the same launch and equations. They cannot be counted as independent observations or converted into a statistical significance.

## How much comes from the source?

For order 1024 we reran the free-end propagation using the **fixed-end stress as a function of donor proper time**, leaving the free-end background intact. This separates a change of input from a change of propagation along one specified comparison path. It is an imposed control. It breaks the free-end stress law.

| Channel | Fixed peak | Free peak | Free background with fixed stress | Reduction in absolute peak separation |
|---|---:|---:|---:|---:|
| Constant | 0.01333535 | 0.01414726 | 0.01334300 | 99.06% |
| Stretches | 0.01333191 | 0.01416169 | 0.01333958 | 99.08% |

These are 8,192-step results. We use $1-|t_{\rm replay}-t_{\rm fixed}|/|t_{\rm free}-t_{\rm fixed}|$. The input history accounts for most of this particular timing shift. The percentage does not measure energy conversion. The signal by itself would be a poor way to infer the geometry if the stress were unknown.

## Which mixtures hide the effect?

This extension was devised after seeing the results. Use orthonormal tensor harmonics and give each a real, constant weight $c_A$ multiplying the same source history. Define the squared norm of the fractional distortion over the whole unit sphere, with the conventional metric factor of two divided out. Orthogonality gives

$$
\mathcal D^2=\sum_A c_A^2 H_{\ell(A)}^2,\qquad
\frac12\frac{d\mathcal D^2}{d\tau}=\sum_A c_A^2 H_{\ell(A)}\dot H_{\ell(A)} .
$$

The derivative is independent of basis orientation within a given order. It concerns a whole-sphere norm of the linear response. It is neither a local detector reading nor a gravitational energy. At the chosen time, **any nonzero mixture of orders 1000, 1024 and 1048** has a falling norm for the fixed end and a rising one for the free end on these runs. Both lower orders have a rising norm in both cases.

Let $B$ be the Euclidean norm of the weights in orders 2 and 256 and $F$ that in the three finer orders. Put $d_\ell=H_\ell\dot H_\ell$. For the fixed case a sufficient condition for a falling norm, sharp over the possible allocations of these weights, is

$$
\frac{B}{F}<\sqrt{\frac{\min_{\rm fine}(-d_\ell)}{\max_{\rm broad}d_\ell}} .
$$

The smallest critical ratio in the [tables](results.json) and [extension](fine.json) was 0.30917. A ratio of **0.30 or less** retained the distinction. For a counterexample, give order 1000 weight one and order 2 weight 0.4. The norm grows for both ends. All weights can be scaled down together. The criterion is restricted to these five orders, the specified instant and a shared temporal profile. A material calculation should predict the distribution of weights before this test could constrain a physical source.

## Another check at first arrival

The [leading-edge derivation](equations.md) gives fifth-power growth just after the stress turns on for constant length. If the order-256 and order-1024 amplitudes are each divided by the order-2 amplitude, the ratio of their initial slopes must be $66040/1050616\approx 0.0628584$ for a common drive. The background and absolute stress cancel. At donor-time offset 0.0001 the 8,192-step secants give 0.0628691. The individual secants differ from their limiting slopes by about 16% because the drive changes rapidly. The finite-offset agreement of the ratio is a consistency check only.

## Reproduce

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and GNU patch in the repository, plus Matplotlib 3.10.8 for the figure. From this directory, with fresh output paths, run

~~~sh
export OPENBLAS_NUM_THREADS=1
python -I -B tensor.py --check --output /tmp/null.json
python -I -B radial/check.py --research .. --output /tmp/radial.json
python -I -B compare.py --null /tmp/null.json --radial /tmp/radial.json
python -I -B tensor.py --fine --check --output /tmp/null-fine.json
python -I -B plot.py --output /tmp/response.png
~~~

* [tensor.py](tensor.py) verifies [18 inputs](inputs.sha256). It inserts a read-only callback into the pinned background code in memory. Stretching uses the hash-checked patch from the pressure test. No historical file changes. For each outgoing cut, radial quadrature advances the outgoing derivative from the empty interior, through the donor jump and to the receiver. The two null grids use inward rays launched at the donor and receiver respectively. Adams prediction and two implicit corrections advance the rescaled field. New rays start at lower order. We stop before the earliest disturbance could reach the center and return.
* [radial/check.py](radial/check.py) evolves the unscaled field using radial intervals and Runge–Kutta time steps. It also evolves an exact vacuum wave to test the implementation. It uses the same spherical background calculation and stress law as the first solver. The two tensor codes agree to within $7.9\times10^{-11}$ in the selected rate and $6.9\times10^{-9}$ in peak time across the two standard grids. The difference between resolutions is larger. No rigorous numerical error bound is claimed.
* [compare.py](compare.py) checks the zero-input control, both predictions, agreement and the mixture calculation. The [workflow](../../.github/workflows/tensor-echo.yml) reruns both standard grids and compares against the stored fine extension. The separate command above regenerates that extension. In the primary tables, columns list five single-mode runs, the null drive, then fixed-stress replays at orders 2 and 1024. The curves store time, native and replay amplitudes and their two time derivatives for order 1024. The cut time varies across runs. The prediction clock is common.

The next physical question is whether a local mechanism can generate the assumed angular stress, with enough power in the fine patterns and a common time profile. The simulation begins with excited sources and a contracting shell. It does not produce those initial conditions, establish a hot expanding universe, or identify a higher-dimensional cause of the Big Bang.
