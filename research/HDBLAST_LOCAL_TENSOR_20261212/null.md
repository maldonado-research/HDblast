# A second propagation calculation for the compact source

**Both wave solvers give the same signs at all 36 readings** for the constant-length channel. At the three [later times](plan.md) the distortion norm grows for a fixed end and falls for a free end at all three patch radii. In the [earlier window](../HDBLAST_TENSOR_BAND_20261212/) the two smaller patches give the reverse distinction, while the largest patch gives a falling norm for both ends.

The table gives $10^{12}$ times the estimate of $\tfrac12\,d\mathcal D^2/d\tau$ per unit coupling squared, for the [bump normalized to unit spatial norm](smooth.md). Receiver time runs from first light. Each set of columns gives the start, center and end of a timing window. These numbers measure a whole-sphere distortion in the model. The largest radius is the outer [causal envelope](../HDBLAST_TENSOR_BAND_20261212/causality.md). Preparation by a single launch event has not been established.

| Radius | End | Method | 0.0136125 | 0.0137500 | 0.0138875 | 0.016137 | 0.016300 | 0.016463 |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 0.001 | Fixed | Null | −0.088539 | −0.068304 | −0.044910 | +0.010218 | +0.019629 | +0.012030 |
| 0.001 | Fixed | Radial | −0.088568 | −0.068308 | −0.044885 | +0.010227 | +0.019634 | +0.012026 |
| 0.001 | Free | Null | +0.023595 | +0.024521 | +0.012430 | −0.043587 | −0.039997 | −0.036683 |
| 0.001 | Free | Radial | +0.023593 | +0.024552 | +0.012462 | −0.043590 | −0.040000 | −0.036683 |
| 0.00123 | Fixed | Null | −0.011723 | −0.009816 | −0.002977 | +0.074649 | +0.084710 | +0.070052 |
| 0.00123 | Fixed | Radial | −0.011735 | −0.009816 | −0.002949 | +0.074655 | +0.084707 | +0.070050 |
| 0.00123 | Free | Null | +0.018422 | +0.062848 | +0.085454 | −0.067137 | −0.070736 | −0.072602 |
| 0.00123 | Free | Radial | +0.018422 | +0.062878 | +0.085491 | −0.067139 | −0.070739 | −0.072605 |
| 0.00146 | Fixed | Null | −0.107163 | −0.145458 | −0.153518 | +0.284652 | +0.325774 | +0.298409 |
| 0.00146 | Fixed | Radial | −0.107135 | −0.145461 | −0.153544 | +0.284671 | +0.325776 | +0.298407 |
| 0.00146 | Free | Null | −0.349243 | −0.289660 | −0.197736 | −0.035582 | −0.034334 | −0.035844 |
| 0.00146 | Free | Radial | −0.349247 | −0.289678 | −0.197743 | −0.035582 | −0.034322 | −0.035839 |

## What is compared

The [script](null_check.py) uses 2,048 background steps, $p=0$ and both reflection signs. The [null solver](../HDBLAST_TENSOR_ECHO_20261212/tensor.py) evolves on both families of light rays. It supplies the receiver amplitude and its proper-time derivative to a cubic Hermite interpolant. The [radial solver](../HDBLAST_TENSOR_ECHO_20261212/radial/check.py) evolves on a moving radial grid with 64 gap and 384 interior intervals. It supplies only the amplitude to a cubic spline, whose derivative gives the rate. The wave methods share the background calculation and imposed source. Null cuts stop after the last cut at or below 0.0167. The radial history includes two samples starting with the first at or above 0.0167.

Write $n=\ell+1$ and let $w_\ell$ be the squared projection divided by the full squared stress norm. The [sampled sum](sampling.md) through $n=K$ is

$$
S_{D,K}(\tau)=D\sum_{j=1}^{K/D}w_{jD-1}H_{jD-1}(\tau)\dot H_{jD-1}(\tau).
$$

The table uses $K=49152$, with spacing $D=512$ for the null solver and $384$ for the radial solver. No renormalization is applied to retained orders. The radial solver also covers every null order, allowing a comparison at identical angular sampling.

* At the final cutoff the largest absolute difference in the unscaled sums is below $3.66\times10^{-17}$ for the earlier readings and $1.94\times10^{-17}$ for the later readings. These bounds on the computed differences hold both with matched orders and with the two spacings in the table. Relative to the radial entries, the largest differences in the table before rounding are 0.960% and 0.0864%, respectively.
* At the final cutoff the two radial spacings differ by less than $3.37\times10^{-22}$. Increasing the null cutoff from 36864 to 49152 changes the sums by less than $2.0\times10^{-19}$. The earlier cutoff of 12288 gives larger differences. For example, at time 0.0138875 for the smallest patch and free end, the null entry grows from 0.010116 to 0.012430 in the table's units.
* Individual high orders show larger discrepancies. For $n\le12288$ the largest absolute difference in the unweighted rates is below $1.64\times10^{-8}$. For $36864<n\le49152$ it reaches $2.50\times10^{-7}$. At the final radial cut the largest donor jump residual is $1.08\times10^{-6}$, the receiver boundary residual is $2.29\times10^{-7}$ and the rate differs from a one-sided derivative by up to $9.97\times10^{-10}$. All three exceed the original five-order study's respective diagnostic thresholds of $2\times10^{-7}$, $10^{-7}$ and $3\times10^{-10}$.

[The saved results](null.json) include all four cutoffs and residuals. Agreement of weighted sums checks a specific numerical prediction. These calculations do not certify the error of the infinite series, resolve every individual mode or establish a continuous-time sign between the sampled readings.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B null_check.py --output /tmp/null.json
~~~
