# A check with squeezed initial states

[Uniform-radius program](independent.py) · [Calculated differences](independent.csv) · [Earlier radial method](../HDBLAST_SURFACE_FIELD_20261228/uniform.md) · [Rotating coordinates](../HDBLAST_SURFACE_FIELD_20261228/uniform_coupled.md)

## What this checks

A real, physical variation of the oscillator initial conditions tests the derivative of the complete coupled history. The same perturbation enters every appearance of the quantum state, including the surface force, pressure, energy and junction. The comparison uses a different radial coordinate, field rescaling, boundary algorithm, matter variables and oscillator coordinates. Both methods share the material data, symmetry, evolution equations and subtraction prescription. Agreement cannot validate those physical choices.

Use 128 complete harmonic levels and the original preparations A and B. Each of three directions selects the following initial ratio $z_n=b_n/a_n$ in **all** $n^2$ real oscillators at that level.

| Label | $z_n$ |
|---|---|
| re | $\epsilon\,\delta_{n,10}/n$ |
| im | $i\epsilon\,\delta_{n,10}/n$ |
| band | $\epsilon/n$ for $1\le n\le64$, zero otherwise |

In the linear limit, the band measures a signed sum of directional sensitivities. Independent noise would require a sum of squares. In the real harmonic basis, the two rotating coordinates start at
$$
 X_n=(1+z_n)/\sqrt{1-|z_n|^2},\qquad
 Y_n=-i(1-z_n)/\sqrt{1-|z_n|^2}.
$$
This normalization gives unit Wronskian. The initial conformal energy $E_i=\sum n^3 |z_n|^2/(1-|z_n|^2)$ is even and quadratic to leading order in $\epsilon$. Keep the initial radius 2 and gap mass 8. Add $\xi E_i/16$ to the initial matter density in the expansion constraint, and seed the total and quantum energy ledgers with proper energy $\xi E_i/2$ per solid angle. This energy is present before the pulse. The odd difference removes the leading even change. With $|\epsilon|=10^{-4}$ the initial conformal energy is about $10^{-7}$ in each single-level test and $2.08\times10^{-5}$ for the band.

## Numerical comparison

Compute both signs, integrating to emitter age 0.363. Interpolate at the same receiver radius $R=3.75$ for each run separately, then take $(Y_+-Y_-)/(2\epsilon)$. The shifts in emitter and receiver time are retained. Use a local cubic spline with six accepted states on each side. A final fractional time step can leave two samples almost coincident at the far endpoint. Including them in a global spline contaminated small differences in trial calculations. The local fit excludes that endpoint.

The evolution uses the higher-order uniform-radius stencil. The time step is limited by the radial transport speed, oscillator frequency and a cap of 0.00025. A stricter cap of 0.000025 after age 0.21 in the 160-cell A control repeats the earlier launch calculation. The 320-cell run stops well before the rapid late rotation, so this particular change is a combined grid and time-step check. Use the B runs for refinement at common time-step rules.

Columns after `junction_error` are the signed central differences. Here `k` denotes the expansion rate, `rho` the matter density excluding tension, `m` the mass parameter on the gap side of the receiver, `tau` and `u` receiver and emitter proper time, and `E` the conformal quantum energy. The acceleration defect is the difference of the expansion rate from the independently integrated acceleration. The other defects are radial mass minus its integrated balance, total energy balance, conserved charge and quantum energy balance. All are evaluated at the same radius. The `mean_k` column is the arithmetic mean of the two expansion rates. The algebraic residual `junction_error` uses the exact centered product rule at common radius,
$$
 Dk-\frac{(9/8+\bar\rho)D\rho+Dm/(2R^4)}{\bar k}.
$$
Bars denote sign averages and $D$ is the central difference. This residual detects interpolation or bookkeeping error. The acceleration comparison is a different test, since the integration uses pressure and bulk normal stress.

## Reproduce

With Python, NumPy and SciPy from this study and the adjacent autonomous source folder, run

    OPENBLAS_NUM_THREADS=1 python3 -IB independent.py
    OPENBLAS_NUM_THREADS=1 python3 -IB independent.py --full

The short command checks a pair of B histories for level ten with 160 radial cells. The full command checks all listed pairs.
The independent calculation uses finite differences of the full nonlinear system. It checks selected directions at one radius and one frequency cutoff. It cannot bound the error over all possible perturbations or certify the behavior of a fluctuating metric beyond linear response.

## Sensitivities

The entries give $10^6 Dk$ at radius 3.75. The default amplitude is $10^{-4}$, and the half-step column varies that amplitude alone.

| Input | Direction | 160 cells | 320 cells | 320, half amplitude | 640 cells |
|---|---|---:|---:|---:|---:|
| A | re | 6.790851 | 6.789884 | — | — |
| A | im | −7.476064 | −7.473708 | — | — |
| A | band | −5.538105 | −5.447407 | — | — |
| B | re | 6.582842 | 6.581850 | 6.581855 | — |
| B | im | −7.260524 | −7.257995 | −7.257994 | — |
| B | band | −5.477802 | −5.386553 | −5.386550 | −5.382521 |

Halving the B amplitude changes each derivative by less than one part per million. The larger uncertainty comes from resolving the coupled history. For the B band, the change from 160 to 320 cells is about 1.7%, falling to about 0.075% from 320 to 640. Its absolute acceleration defect derivative falls from $1.30\times10^{-7}$ to $5.52\times10^{-9}$ to $1.97\times10^{-10}$. The largest absolute algebraic residual across all 16 comparisons is below $3.5\times10^{-12}$. These are numerical diagnostics and supply no rigorous bounds on the limiting values.
