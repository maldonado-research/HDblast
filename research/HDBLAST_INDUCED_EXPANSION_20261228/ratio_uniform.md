# Does the expansion change survive independent evolution?

[Repeating the calculation](ratio_uniform.py) · [Results](ratio_uniform.csv) · [Underlying finite differences](independent.md)

Use the uniform-radius shell solver at 320 cells with 128 levels and initial squeezes $z_n=\pm10^{-4}/n$ for level ten alone or for every level through 64. The seed is real and is applied to each of the real oscillators in the selected multiplets. Extend the complete coupled solver to emitter age 0.397. Initialize expansion and both energy ledgers with the initial squeeze energy. For A, limit the emitter-age step to 0.000025 after age 0.21 because this experiment reaches the onset of rapid rotation.

In each signed history interpolate the expansion rates $l=k(3.5)$ and $h=k(4)$ locally in radius. Evaluate the percent change $P=100(h/l-1)$ before averaging the two signs or differencing them. Write a bar for the sign average and $D$ for the central difference per unit initial squeeze parameter. The difference of the two ratios obeys
$$
 DP=100\frac{\bar l Dh-\bar h Dl}{l_+ l_-}.
$$
The denominator uses the product of the two signed lower-radius rates. The linear-response formula is recovered as the amplitude tends to zero. Evaluating the actual ratios and the product identity checks the sign conventions and arithmetic. Replacing both endpoint rates with the integrated acceleration at the same radius tests a separate route to expansion. Both estimates share each trajectory.

In the CSV, k_lo and k_hi are the sign averages. The percent columns give averages of $P$, while the dpercent columns give its derivatives in percentage points per unit squeeze parameter. An average differs from the unperturbed value by terms beginning at second order for a smooth response. This test targets a deterministic mean contrast and two coherent response directions. Their derivatives alone cannot give a variance across all independent quantum inputs.

## Reproduction

    OPENBLAS_NUM_THREADS=1 python3 -IB ratio_uniform.py

The four pairs require eight independent shell integrations, including modes and wall reaction. Their trajectory end time differs from the one-radius checks.

## Numerical results

| Input | Seed | Mean change (%) | Derivative | Derivative from integrated acceleration |
|---|---|---:|---:|---:|
| A | re | −0.33566564 | −0.000589435 | −0.000589441 |
| B | re | −0.27081786 | −0.000569473 | −0.000569480 |
| A | band | −0.33566565 | +0.000494129 | +0.000495639 |
| B | band | −0.27081786 | +0.000492776 | +0.000494297 |

The A minus B separation is approximately −0.064848 percentage points for both tests. The two expansion methods differ by less than 0.00000060 percentage points in the sign averages. Their derivative discrepancy reaches about 0.31% for the coherent band, larger than for level ten. The script repeats the radius interpolation using a local quintic spline and requires changes below $10^{-10}$ in the mean percent and $3\times10^{-9}$ in its derivative. These diagnostics address numerical consistency alone.
