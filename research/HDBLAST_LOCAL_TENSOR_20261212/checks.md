# Reconstructing the timing test

[2,048 steps](response-2048.json) · [4,096 steps](response-4096.json) · [8,192 steps](response-8192.json) · [Propagation](propagate.py) · [Analysis](response.py) · [Verification](verify.py)

## Inputs and test split

Each angular order uses the [same background and stress law](../HDBLAST_TENSOR_ECHO_20261212/). In material coordinates the shape multiplies $\epsilon E_Y/R^3$ on both donors. We take $\epsilon$ infinitesimal. The sign label $-1$ means fixed end, $+1$ free. The length exponent $p$ equals 0 for constant length and 1 for length proportional to radius. We call the equal-time squared norm of the metric distortion, with the factors $2\epsilon$ removed before squaring, $\mathcal D^2$. Time is measured at the receiver, in units of the anti-de Sitter length with light speed one.

The [standard profile](smooth.md) has $v=\exp[\alpha(1-1/(1-(\chi/a)^2))]$ inside the cap with $\alpha=1$. Normalize each full TT field separately. We used the 24 radii from 1000 to 1460 microradians in steps of 20 to select a later time in the constant-length pilot. The [recorded test](plan.md) adds the 23 halfway radii 1010 through 1450 and checks both laws. A further six profiles use $\alpha=0.75,1.25$ at 1000, 1230 and 1460. The mixtures and the 8,192-step runs are follow-ups.

## Computing a whole pattern

The [radial solver](../HDBLAST_TENSOR_ECHO_20261212/radial/) uses $m=\text{steps}/32$ cells in the gap, $6m$ inside the donor. We retain the quiet interval before onset and stop two stored cuts into the range starting at receiver time 0.0167. The change to the solver exposes its receiver history instead of evaluating the old five-order summary. Fit a cubic spline through the amplitudes in proper time, using the default not-a-knot conditions. The derivative comes from this spline. Keep every knot in the test window and clip the outside pieces at its endpoints.

For $n=\ell+1$ sum to $n=98304$ with stride 256 on the two planned meshes. Compare separately the two disjoint subsets $n=512k$ and $n=512k+256$ for positive $n$, each with multiplier 512. The refinement uses $n=512k$. The [sampling argument](sampling.md) applies to both windows using the longer horizon bound, for every shape here. It applies to cross terms by polarization with support bounded by the larger cap. These are quadratures of the unfiltered sum, even though they skip most individual integer orders. The infinite-sum identity needs a smooth spatial bump, common time drive and the stated geometric assumptions.

The calculation retains signed coefficients. Their signs follow from the basis with positive leading radial coefficient at the chosen pole. The primary 192-node quadrature uses the [polynomial recurrence](smooth.md). A second 256-node calculation uses $s=\sin\chi$, $c=\cos\chi$, $N=\int s^6(4v^2+v'^2/2)\,d\chi$ and

$$
c_{n-1}=\frac{\int_0^a s v\{[3c^2-(n^2-1)s^2]\sin(n\chi)-3nsc\cos(n\chi)\}\,d\chi}
{\sqrt{\pi N(n^2-4)}}.
$$

This follows by differentiating $\sin(n\chi)/s$ twice in $\cos\chi$. The implementation checks all 20,352 signed coefficients at absolute tolerance $10^{-12}$. Neither approach rescales the retained coefficients to sum to unit squared norm. The largest deficit in the stride-256 weight sum is below $2.12\times10^{-5}$. This is a quadrature diagnostic, not a bound on the propagated tail.

## Checking an interval

Express each amplitude piece as a degree-three Bernstein polynomial on a unit interval and its derivative in receiver time as degree two. If $u_i,v_j$ are Bernstein coefficients of polynomials of degrees $m,n$, the product coefficients are

$$
w_k=\sum_{i+j=k}\frac{\binom mi\binom nj}{\binom{m+n}k}u_i v_j.
$$

Sum with the angular weights for the rate $S=\sum c_\ell^2 H_\ell\dot H_\ell$ and power $P=\sum c_\ell^2 H_\ell^2$. Elevate the degree-five numerator to degree six. The coefficient at $k$ becomes $k w_{k-1}/6+(1-k/6)w_k$ with missing terms omitted. All power coefficients are positive. The ratio $g=S/P$ lies between the smallest and largest corresponding coefficient ratios since it is their convex average. The report uses floating point throughout.

The table shows the ranges of the coefficient ratios over all segments, both laws and the **23 new radii**. Values are rounded in inverse model time. The other 24 standard radii and six variants preserve the later signs. Across all 53 cases on both planned grids the fixed margin exceeds 13 and the free margin exceeds 9 in absolute value.

| Steps | Fixed end | Free end |
|---:|---:|---:|
| 2048 | 15.58 to 128.42 | −72.11 to −18.37 |
| 4096 | 15.62 to 128.44 | −72.10 to −18.37 |
| 8192 | 15.63 to 128.45 | −72.09 to −18.37 |

On the first two grids the disjoint-subset coefficient ratios differ from the combined ones by less than $5\times10^{-9}$ in either window. Cutting the upper order in half changes corresponding ratios by less than 0.000044, cutting it to a quarter by less than 0.018. These diagnostics compare coefficients, not the pointwise difference of rational functions. The largest change in a reported late lower or upper limit across 53 profiles and both ends and laws is 0.051 or less between 2048 and 4096, then 0.012 or less to 8192. A [second propagation calculation](null.md) checks 36 selected readings with a different representation of the same background.

## When shapes overlap

For profiles sharing the same center, degree-two harmonic, orientation and timing, a superposition with coefficients $t_i$ gives

$$
S=\sum_{i,j}t_i t_j K_{ij},\qquad
K_{ij}=\sum_\ell c_{\ell i}c_{\ell j}H_\ell\dot H_\ell .
$$

We tested **all 1,431 unordered pairs including the diagonal** at each time piece. Multiplying by $10^{12}$ and the negative of the reflection sign, the smallest Bernstein coefficient over all pairs exceeds 0.0073 in the later window at full cutoff on every grid. Thus any nonzero nonnegative combination retains the signs on the interpolated solutions. This is an entrywise test. It does not require positive definiteness or imply the result for weights of opposite sign.

For the counterexample set $t_{1000}=1$, $t_{1460}=-1$ on the two standard unit profiles, all other weights zero. Reversing the overall sign gives the same result. The difference is smooth, weakly TT and confined to the larger cap. It is left unnormalized. On the fine 4,096-step grid, at 0.01630 and constant length, $10^{12}S$ is about **+0.20656 fixed and +0.01534 free**. The lowest coefficient is above +0.00067 across both laws, signs and all three grids at full cutoff. Opposing contributions can erase the distinction even though either profile alone passes.

## Resolution limits

The maximum over angular samples and all four runs of each final-cut residual is shown below. The last column compares the boundary rate with a one-sided derivative. The earlier low-order study used thresholds of $2\times10^{-7},10^{-7},3\times10^{-10}$ respectively. Some individual high orders on the planned grids exceed those thresholds. That motivated the third run.

| Steps | Highest n | Donor jump | Receiver boundary | Rate difference |
|---:|---:|---:|---:|---:|
| 2048 | 98304 | 4.56e−6 | 2.31e−7 | 3.73e−8 |
| 4096 | 98304 | 8.06e−7 | 4.14e−8 | 1.36e−9 |
| 4096 | 49152 | 1.66e−7 | 9.27e−9 | 6.10e−11 |
| 8192 | 98304 | 9.72e−8 | 1.73e−9 | 6.43e−11 |

The 8,192-step runs meet the previous criteria at the full cutoff on their sampled orders. These checks do not bound the continuum solution, the tail beyond the cutoff, or a shared error in the background. The growth test concerns the full sphere of the model. Converting it into a local signal in a realistic expanding cosmology remains open.
