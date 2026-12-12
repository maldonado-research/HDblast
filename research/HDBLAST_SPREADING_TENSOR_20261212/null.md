# Checking the spreading stress with light rays

**Both wave methods give the same signs at all 18 readings.** At patch radius 0.001 radians, the fixed-end distortion grows at the first two readings and fades at the last. At the other two radii both ends give a fading distortion at all three readings. Each of these profiles therefore has a counterexample to the [proposed sign rule](plan.md) for the constant-length channel.

The table gives $10^{12}$ times the estimate of $\tfrac12\,d\mathcal D^2/d\tau$ per unit coupling squared, using the full initial spatial norm for normalization. The columns are receiver times. Both methods use the same 128 orders through $n=49152$.

| Radius | End | Method | 0.016137 | 0.016300 | 0.016463 |
|---:|---|---|---:|---:|---:|
| 0.001 | Fixed | Null | +0.013838 | +0.013575 | −0.001772 |
| 0.001 | Fixed | Radial | +0.013832 | +0.013561 | −0.001768 |
| 0.001 | Free | Null | −0.013953 | −0.014638 | −0.015569 |
| 0.001 | Free | Radial | −0.013960 | −0.014641 | −0.015568 |
| 0.00123 | Fixed | Null | −0.075529 | −0.058589 | −0.047660 |
| 0.00123 | Fixed | Radial | −0.075528 | −0.058593 | −0.047661 |
| 0.00123 | Free | Null | −0.063203 | −0.056066 | −0.051298 |
| 0.00123 | Free | Radial | −0.063203 | −0.056067 | −0.051299 |
| 0.00146 | Fixed | Null | −0.237993 | −0.222534 | −0.190315 |
| 0.00146 | Fixed | Radial | −0.237995 | −0.222531 | −0.190315 |
| 0.00146 | Free | Null | −0.160097 | −0.154284 | −0.147639 |
| 0.00146 | Free | Radial | −0.160095 | −0.154285 | −0.147640 |

Before scaling and rounding, the largest absolute difference is $1.36\times10^{-17}$ and the largest difference relative to the radial value is 0.223%. Increasing the null cutoff from 36864 to 49152 changes these sums by less than $9.53\times10^{-20}$. Those comparisons do not bound the infinite tail, certify individual high orders or determine the signs between readings. The second solver checks only these three radii, times and one material law.

## How the two calculations differ

The [null calculation](null_check.py) uses 2,048 background steps and the constant-length channel. It takes the [earlier null solver](../HDBLAST_TENSOR_ECHO_20261212/tensor.py), checks its hash and modifies only the applied stress in memory. For each physical order it multiplies the donor drive by $\cos(n\eta/2)$, where $n=\ell+1$. It leaves the three control channels alone. It checks that the quiet control remains zero and the unmodulated order 1024 reproduces the earlier amplitude and rate at receiver time 0.01375.

The donor conformal clock starts at the onset $s_*$. On each pair of consecutive outgoing cuts, the solver uses the donor radius $R$ and its velocity $dR/ds$ to build a local cubic Hermite interpolant of $1/R$ with endpoint slopes $-R'/R^2$. It integrates that polynomial by the two-point Gauss rule, clipping the first contributing interval to $s_*$. This gives the running clock $\eta(s)=\int_{s_*}^s du/R(u)$ for the drive. The [radial calculation](spread.py) instead integrates a cubic spline fitted to $1/R$ and evaluates the phase at the stages of its time integrator. Both calculations use the same moving background and prescribed source law.

At the receiver, the null method uses both amplitudes and rates from the wave equations for cubic Hermite interpolation. The radial method differentiates a cubic spline through amplitudes. For each time we compute

$$
S_K=384\sum_{j=1}^{K/384} w_{384j-1}H_{384j-1}\dot H_{384j-1}.
$$

Here $w_\ell$ is the squared projection of the [initial smooth axial pattern](../HDBLAST_LOCAL_TENSOR_20261212/smooth.md) divided by its full squared norm. The null check uses the polynomial recurrence and 192 quadrature nodes. It compares with the even subgrid in the [radial results](spread-2048.json), so the angular orders match. The [null results](null.json) include four cutoffs and the conformal clock at the three reported receiver times.

## Reproduce

The first command recomputes the null results independently of any radial output. The second compares the two saved tables. To repeat the comparison from the temporary radial histories, pass their directory to `--radial` in place of the JSON file.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -I -B null_check.py --output /tmp/null.json
python -I -B null_check.py --radial spread-2048.json
~~~
