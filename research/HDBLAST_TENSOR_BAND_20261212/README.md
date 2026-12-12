# Does the echo test survive a clock error?

**It does over this narrow range in the simulation.** We checked a ±1% uncertainty in when to read the shell’s distortion. At every tested angular order from 1000 through 1048 the distortion was fading for a fixed reflecting end and growing for a free end. A second calculation found the same signs.

Two limitations matter. Broader patterns can hide the distinction. And [a causal calculation](causality.md) shows how little of the source a single event at launch could reach by the time the assumed stress begins. The physical origin of that pattern is still open.

[Recorded test](https://github.com/maldonado-research/HDblast/commit/57741a0d506a6eef9bceba8b2e1fad88b83466f5) · [Original study](../HDBLAST_TENSOR_ECHO_20261212/) · [2,048 steps](window-2048.json) · [4,096 steps](window-4096.json) · [Radial check](radial.json) · [Angular reach](causality.md)

![A pair of rate ranges at each angular order for the two channel laws. All free-end ranges are above zero. All fixed-end ranges are below.](band.png)

## What was predicted

The [previous study](../HDBLAST_TENSOR_ECHO_20261212/) tested three fine angular orders at a chosen instant. We checked the time window for those three first. Then we [recorded the extension](plan.md) before testing the 46 intervening orders. The initial data, switch parameters, pressure laws and linear stress profile are unchanged. Each order describes a spatial pattern on a unit three-sphere. These are not measured sky multipoles.

Use receiver time from first light, $\tau\in[0.0136125,0.0138875]$. At all 49 fine orders we predicted positive amplitude, a negative rate for the fixed end and a positive rate for the free end throughout this window. We also predicted a sign distinction for mixtures with a broad-to-fine weight ratio up to 0.29. Those tests passed on both grids.

| Steps | Channel length | Fixed rate range | Free rate range | Sufficient ratio from separate extrema |
|---:|---|---:|---:|---:|
| 2048 | Constant | −14.192 to −6.933 | 2.222 to 10.720 | 0.29307 |
| 2048 | Follows radius | −14.170 to −6.946 | 2.374 to 10.847 | 0.29328 |
| 4096 | Constant | −14.209 to −6.948 | 2.208 to 10.706 | 0.29344 |
| 4096 | Follows radius | −14.186 to −6.962 | 2.360 to 10.833 | 0.29365 |

Rates are $10^6\dot H_{T,w}$ per unit coupling, rounded, over the entire interval and all fine orders. We used every knot and the stationary points of the pieces, including both interval endpoints. The [radial calculation](radial.py) uses a cubic spline through amplitudes alone. It agrees with the null solver’s window extrema within $1.6\times10^{-14}$ in amplitude and $9.8\times10^{-11}$ in unscaled rate. Both codes use the same background and assumed stress. Grid and method agreement cannot establish the physical source or observational significance.

## How the distinction can disappear

Write the pattern as a sum of orthonormal tensor harmonics with real weights $c_j$ and a common temporal profile. The squared norm of the fractional distortion over the whole three-sphere, with the factor of two in the metric removed, is $\mathcal D^2=\sum_j c_j^2 H_j^2$. Define $d_j=H_j\dot H_j$. Then

$$
\tfrac12(\mathcal D^2)'=\sum_j c_j^2d_j,\qquad
x=\frac{\sqrt{\sum_{\ell=2,256}c_j^2}}{\sqrt{\sum_{1000\le\ell\le1048}c_j^2}} .
$$

The sums include all components at the indicated orders, and the fine part must be nonzero. The **amplitude ratio** $x$ is neither an energy fraction nor a fraction of the modes. Weights may be made arbitrarily small together to stay in the linear regime. A local observer need not see the whole-sphere norm.

For the free end every product here is positive. For the fixed end the broad products are positive and the fine ones negative. For any allocation, a sufficient condition for a falling norm is

$$
x^2<\frac{\min_{\rm fine}(-H_j\dot H_j)}{\max_{\rm broad}(H_j\dot H_j)}
$$

at every time. The recorded test used separate time extrema of each amplitude and rate to bound these products. That approach can combine extrema reached at different times.

### A tighter check using common times

We developed this part after seeing the results. On a Hermite segment of duration $h$, the cubic amplitude control points in the Bernstein basis are $(H_0,H_0+h\dot H_0/3,H_1-h\dot H_1/3,H_1)$. The derivative is quadratic. Call their coefficients $b_i$ and $a_j$. The product has degree at most five and coefficients

$$
D_k=\sum_{i+j=k}\frac{\binom3i\binom2j}{\binom5k}b_i a_j .
$$

[bernstein.py](bernstein.py) uses exact fractions of the binary sample values and clips the first and last segments with de Casteljau subdivision. It covers both the intended decimal window and its floating-point representation. Each Bernstein basis function is nonnegative, and the basis sums to one. At each segment and coefficient index, a fixed-end test is $\max_{\rm fine}D_k+x^2\max_{\rm broad}D_k<0$. This proves a negative weighted sum at **every time** on those interpolants. For the free end it checks all products are positive.

The first column of numbers below gives a ratio that works for every allowed allocation. In the second column we can make the fixed-end sum positive at the left endpoint by using only order 1000 with weight 1 and order 2 with the given weight. This brackets the largest safe ratio for each set of interpolated curves.

| Steps | Channel | Works throughout | Can fail at the start |
|---:|---|---:|---:|
| 2048 | Constant | 0.300826 | 0.300827 |
| 2048 | Follows radius | 0.301161 | 0.301162 |
| 4096 | Constant | 0.301208 | 0.301209 |
| 4096 | Follows radius | 0.301536 | 0.301537 |

The last digits resolve a polynomial calculation. Changes with grid resolution are much larger. **0.300 works in all four tables, while 0.302 can erase the distinction.** An [8,192-step check](endpoint.json) of just that two-order mixture at the left endpoint gives critical weights 0.30126 and 0.30159. It does not repeat the full band. Exact arithmetic on the saved numerical values does not bound errors in the differential equations or their numerical solutions. Other launch parameters, modes outside the tested set, differing temporal phases and unknown material dynamics can change the result.

## Reproduce

Use the [parent study’s environment](../HDBLAST_TENSOR_ECHO_20261212/#reproduce). The scripts in this folder use its pinned background and propagation codes. The window script changes the order list in an isolated instance of the solver. The radial check replaces only its final report function to recover the amplitude history. Neither edits historical source files.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -I -B window.py --steps 2048 --check --output /tmp/w2048.json
python -I -B window.py --steps 4096 --check --output /tmp/w4096.json
python -I -B radial.py --output /tmp/radial-band.json
python -I -B endpoint.py --output /tmp/two-orders.json
python -I -B cone.py --output /tmp/reach.json
python -I -B chart.py --output /tmp/band.png
~~~

The [workflow](../../.github/workflows/band.yml) reruns both window tables. The remaining commands are additional checks and figure generation. This GitHub extension follows the [archived first tensor test](https://doi.org/10.5281/zenodo.25114652) and is outside that deposit.
