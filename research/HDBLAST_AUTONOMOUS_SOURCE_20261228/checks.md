# Reproduction, error checks and sources

[Study](README.md) · [Material](material.md) · [Moving geometry](gravity.md) · [Heat](thermal.md) · [Particle beam](kinetic.md)

From the study directory use Python 3.12 with assertions enabled. The first three checks use only the standard library. The remaining calculations use NumPy, SciPy and SymPy. The report uses Matplotlib. No network or private input is required.

    sha256sum -c SHA256SUMS
    python3 -IB audit.py
    python3 -IB thermal.py
    python3 -IB kinetic.py
    export OPENBLAS_NUM_THREADS=1
    python3 -IB junction.py
    python3 -IB compare.py
    python3 -IB alternate.py
    python3 -IB measure.py
    python3 -IB brief.py

The last command rebuilds the PDF. Run the checksum first. The compact tests cover the saved samples and inequalities. They do not replace the moving-boundary integrations.

## Independent comparisons

* [Source equations](source.py) and [experiment](compare.py). Integrate $q=\psi_r$ in inverse radius $x=(1/s-1/r)/(1/s-1/R)$. The advection coefficient is $[H/(2r^2)+(1-x)s'/s^2+xR'/R^2]/(1/s-1/R)$. Use local cubic radial quadrature, third-order inward differences with second-order ends, and RK4 with 13 time steps per radial cell through 0.52. Reconstruct mass with integrating factor $a$. For nonzero return predict the endpoint from the last four interior values only for the quadratures. Use the reflected characteristic in the derivative stencil. Recompute the [material table](material.csv) from a 640-cell design through 0.522 with 8352 steps. The stored six columns are clock, potential height, two target displacements and two force components in the material frame.
* [Second solver](alternate.py). Share the initial constants and clock spline, then use $Y=(r/e)^{3/2}\psi$ and $Y_r$ on a uniform radius grid. Integrate $(r^2H)_r$ with corrected trapezoids. Iterate the boundary value with the radial constraints until the endpoint change is below $2\times10^{-12}$. Advance total proper surface energy and total source charge, recovering the positive clock speed from energy. This avoids differentiating the spline to drive the clock. Advance $R^4\rho$ for the receiver. Limit the RK4 step by transport speed and 0.00025.
* [Symbolic checks](junction.py) cover the normal acceleration from the metric, both Israel equations, mass flux, receiver work, material derivatives, torque, energy and charge continuity. They test algebra, with no implication of global well-posedness.
* [Tables](measure.py) sample [source histories](source.csv) at 261 ages and [receiver densities](wall.csv) at 321 radii. The first radius has zero density in both runs. Omit this undefined ratio. Columns marked soft and stiff mean coefficients 0 and 200 respectively in the extra quadratic term. They do not specify sound speeds. Zero and echo mean reflection amplitude 0 and +0.05. To replace the tables in a scratch copy, pass `--write` to measure.py.

### Grid comparison

The entries are changes between the reflected run and zero-return control for each material. The source column uses units of $10^{-6}$ at age 0.52. The receiver column is a percent change at radius 4.5. Radial comparisons use cubic interpolation inside the data range.

| Formulation | Cells | Source, 0 | Source, 200 | Receiver, 0 | Receiver, 200 |
|---|---:|---:|---:|---:|---:|
| Inverse radius | 160 | +206.88 | -33.74 | +0.31469 | -0.03505 |
| Inverse radius | 320 | +208.07 | -33.83 | +0.31449 | -0.03492 |
| Inverse radius | 640 | +208.23 | -33.84 | +0.31446 | -0.03490 |
| Uniform radius | 160 | +203.29 | -33.19 | +0.31279 | -0.03564 |
| Uniform radius | 320 | +207.32 | -33.75 | +0.31429 | -0.03502 |

Across the finest two formulations the density changes differ by less than 0.0003 percentage points. The largest absolute discrepancies in the first method at 640 cells are below $5\times10^{-7}$ for receiver mass, $2\times10^{-9}$ for expansion rate, $8\times10^{-9}$ for charge per face, $10^{-10}$ for source mass and $10^{-12}$ for radiation energy. The second method at 320 cells has receiver mass error below $6\times10^{-6}$. There is no certified continuum enclosure. Interpreting very small differences before the causal return as physical would be unsafe. The first solver checks that flux changes stay below $10^{-8}$ through samples before age 0.15.

The materials share an ideal continuous reference trajectory by construction. Fitting finitely many clock values and integrating with both radii free makes agreement approximate. On the first 640-cell grid each reference source radius stays within $2\times10^{-8}$ of 1.8, and the sampled reference currents differ by less than $2\times10^{-6}$. Both methods share the fitted table, the spherical ansatz and the assumed wall conversion law. Agreement tests the evolution under those assumptions.

## External context

* [Alcubierre et al.](https://arxiv.org/abs/1906.08959) and [Megevand](https://arxiv.org/abs/2512.14921) study complete angular multiplets with spherical total stress, including anti-de Sitter examples. Here the angular section is a three-sphere and the boundary emits a pulse.
* [Adil et al.](https://arxiv.org/abs/2603.14693), revised July 2026, reconstruct a scalar potential from an expansion history. The distinction between fitting a history and predicting a perturbed response motivates the independent change of the wall. Their spacetime and matter model differ from these.
* [Le](https://arxiv.org/abs/2605.25417), revised September 2026, finds sign changes with different elastic response laws in a rotating weak-field shell. [Bolívar, Abellán and Vasilev](https://arxiv.org/abs/2612.29547), a December 2026 preprint, study a recoiling radiating shell with a flat interior. Neither supplies the present potential or thresholds.
* [Zahn](https://arxiv.org/abs/1512.05512) develops dynamical boundary conditions for a free scalar. The present coupled gravity and dissipation problem requires its own well-posedness analysis. [Giovannetti et al.](https://arxiv.org/abs/1312.6225) discuss bosonic optical channels. Our entropy bounds follow directly from Gibbs' inequality under an explicit mode-count assumption.

The related [quiet-cloud pulse](https://github.com/maldonado-research/unified-theory-of-everything/blob/main/checkpoint_2026_12_27/quiet/RELATED.md), [surface clocks](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/boundary) and [conserved-charge diagnostic](https://github.com/maldonado-research/AntiMatter/tree/main/research/rounds/2026-10-01_transport_gate) motivate separate flux, identifiability and charge checks. Their numerical results are not inputs. All numbers in this study are model quantities.
