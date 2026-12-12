# Does the echo test survive a spreading source?

**No, at the speed and time we specified.** The two reflectors gave different signs for all 47 standard patch sizes when the spatial stress pattern stayed in place. When we let the pattern spread at half the local speed of light, **none of the 47** kept the expected distinction throughout the same time window. The fixed-end distortion was fading by the last reading in every case. The free-end distortion kept fading as predicted.

This rules out using this sign rule as a diagnosis of the reflecting end alone in these two source models. It leaves open other speeds, other stresses and other measurements. The experiment has no astronomical data. It concerns a contracting model shell and does not explain the start of a hot expanding universe.

[Recorded test](https://github.com/maldonado-research/HDblast/blob/17deeb595583c9815128ca37f660ca060fb3a1ef/research/HDBLAST_SPREADING_TENSOR_20261212/plan.md) · [Fixed pattern](../HDBLAST_LOCAL_TENSOR_20261212/) · [Two-page overview](../HDBLAST_LOCAL_TENSOR_20261212/brief.pdf) · [Second solver](null.md) · [Zenodo](https://doi.org/10.5281/zenodo.25128437)

![A fixed spatial profile separates the reflection signs at all 47 radii. With spreading both colors are below zero for most radii.](comparison.png)

Each bar covers a time interval and both laws for the internal channel length. Rates are per unit of model time. The chart uses 4,096 steps. The radii refer to patches on an emitting three-sphere, not sky angles.

## Same test, one change

A wave reflects **inside** each source in the [original five-dimensional simulation](../HDBLAST_TENSOR_ECHO_20261212/). A fixed end reverses the sign of its reflected amplitude, a free end preserves it. The wave energy drives a small directional stress. A separate disturbance crosses the gap to the receiving shell. We measure how fast the norm $\mathcal D$ of that shell's whole spatial distortion is changing. The [prior study](../HDBLAST_LOCAL_TENSOR_20261212/checks.md) identified a later interval where the sign of $\dot{\mathcal D}$ separated these reflectors. We kept that interval. We did not look for a replacement time.

The [test plan](plan.md) specified growth with the fixed end and fading with the free end over $[0.016137,0.016463]$. The 47 initial radii run from 1.00 to 1.46 milliradians by 0.01, with the same [smooth degree-two profile](../HDBLAST_LOCAL_TENSOR_20261212/smooth.md) at each radius. The only change to the physical prescription is that the directional pattern now evolves after onset. The table counts sizes meeting both signs. Each column gives the same counts for constant channel length and length proportional to radius on all three grids.

| Initial pattern | First reading | Middle | Last | Throughout |
|---|---:|---:|---:|---:|
| Fixed in material coordinates | 47 | 47 | 47 | 47 |
| Spreading at half light speed | 7 | 9 | 0 | 0 |

For the spreading case the nine smallest patches, through 1.08 milliradians, give the expected distinction at the center but lose it by the last reading. From 1.09 to 1.46 both distortions fade over the whole interval on the computed interpolants. This grid does not locate a precise transition radius. The 47 radii are deterministic variants, not independent trials or a probability of success.

## A local evolution law

Take the same prescribed transverse, trace-free (TT) initial tensor $Z_0$ on the unit sphere of comoving labels. Let $s$ be donor proper time, $s_*$ the stress onset and $R$ the donor radius. For $s\ge s_*$ set

$$
\eta=\int_{s_*}^s\frac{du}{R(u)},\qquad
Z_{\eta\eta}+v^2(3-\Delta)Z=0,\qquad
Z(0)=Z_0,\quad Z_\eta(0)=0 .
$$

Here $\Delta$ is the rough tensor Laplacian of the unit three-sphere. The spatial operator equals curl squared on TT fields by [the sphere identity](../HDBLAST_LOCAL_TENSOR_20261212/parity.md). It preserves the TT space. Its principal part propagates at speed $v$ in the conformal metric, hence at speed $v$ locally on the donor. We chose $v=1/2$ for a subluminal test. Neither the speed nor the curvature term has been inferred from measurements. With no forcing the positive quadratic quantity

$$
\tfrac12\int_{S^3} (|Z_\eta|^2+v^2|\nabla Z|^2+3v^2|Z|^2)\,d\Omega_3
$$

is conserved by integration by parts. This is an energy of the auxiliary field in conformal time. It does not account for work done on the bulk wave or supply the energy of the initial state.

Since $-\Delta$ has eigenvalue $n^2-3$ for $n=\ell+1$, the exact evolving stress coefficient is

$$
\Pi_\ell(s)=\epsilon\frac{E_Y(s)}{R(s)^3}c_\ell \cos(nv\eta(s)).
$$

It vanishes before onset. The coefficient $c_\ell$ belongs to the unit-norm initial field. Different orders now have different time histories even though each began at rest. No increase of an initial order's absolute spatial coefficient is needed to defeat the test. On the spherical background the added tangential stress has zero trace and spatial divergence and carries no tangential current. This suffices for its separate linear conservation there. The assumed material field, its density, and the coupling still need a joint physical derivation. A time-dependent stress cannot simply be inserted as a fixed material parameter in the [earlier action](../HDBLAST_TENSOR_ECHO_20261212/source.md) without checking that exchange. Two mirrored and aligned initial patches remain an assumption.

## Sampling and checks

The [sampling proof](../HDBLAST_LOCAL_TENSOR_20261212/sampling.md) needs a modification because the donor drive now depends on $n$. In the auxiliary coordinate $z$, multiply a Fourier mode by $\cos(nv\eta)$ by averaging translations by $\pm v\eta$. Each translated drive can move its support by at most $d=vT/4.66$ if $R\ge4.66$. Translation preserves the test-function norms, and its time derivative costs at most one additional spatial derivative. The same energy argument therefore gives a distributional kernel with radius at most $b+d$ for the receiver amplitude and rate. This is a conservative separate sum of angular reaches.

Using the [longer background envelope](../HDBLAST_LOCAL_TENSOR_20261212/sampling.json), $T=0.0112$, $b=0.003255$, $a\le0.00146$ and $d<0.001202$. Thus $384(a+b+d)<2.273<\pi$. The infinite sum may use stride 192 or 384 under those assumptions. The computation still has a finite cutoff. The 2,048- and 4,096-step runs use positive $n$ divisible by 192 through 49152. Two disjoint sums use the even and odd multiples separately with weight 384. The 8,192-step refinement uses multiples of 384 through the same cutoff. This angular quadrature has no relationship to choosing a new filter after the test.

* [spread.py](spread.py) evaluates the phase at every Runge–Kutta stage using an integrated cubic spline for $1/R$. It verifies zero speed against the unmodified receiver history at five orders. [analyze.py](analyze.py) uses the initial signed trigonometric projections, checks three profiles by a second recurrence and computes the [Bernstein bounds](../HDBLAST_LOCAL_TENSOR_20261212/checks.md) on the growth rate. A pass needs the correct sign throughout the interpolant. A fail requires a wrong sign at one of the three actual readings. Anything else is unresolved. There were no unresolved pairs.
* For the three readings define $S=10^{12}\sum c_\ell^2 H_\ell\dot H_\ell$, with the cosine included **inside** the wave solver. The largest, hence closest to zero, final fixed-end $S$ over the two channel laws and 47 radii was −0.0017684, −0.0017708 and −0.0017703 with increasing resolution. All signs at the final reading survive halving the angular cutoff and using either disjoint subset on the planned grids. Over all three readings the maximum absolute change of $S$ from 2048 to 4096 steps was below 0.000051 and then below 0.0000072 to 8192 steps.
* [A second solver](null.md) evolves in null coordinates and integrates its own phase clock. It matches all 18 checked signs for the constant-length case at three sizes and three readings, including the sign reversal of the smallest fixed-end patch. It shares the spherical background and the physical assumptions.
* Individual high orders have larger errors. The first two grids fail at least one of the [earlier residual checks](../HDBLAST_LOCAL_TENSOR_20261212/checks.md). That motivated the finer calculation. These diagnostics at the last solver cut, after the timing interval, do not give rigorous errors for the infinite series or the continuum spacetime.

| Steps and records | Max donor jump | Max receiver residual | Max rate discrepancy |
|---|---:|---:|---:|
| [2048](spread-2048.json) | 1.13e−6 | 3.00e−7 | 1.42e−8 |
| [4096](spread-4096.json) | 1.63e−7 | 1.48e−8 | 7.13e−10 |
| [8192](spread-8192.json) | 1.25e−8 | 8.64e−10 | 4.11e−11 |

The next physical question is whether a material action that pays for this stress can keep the angular pattern effectively stationary for long enough. A credible echo prediction must follow from that dynamics or remain valid across its allowed variation. The timing sign alone fails that robustness test here.

## Reproduce

Use the [same environment](../HDBLAST_LOCAL_TENSOR_20261212/#reproduce) and the [sparse input list](../../.github/workflows/spreading-tensor.yml). The commands below recompute the two solvers in temporary directories and compare with the stored results. The workflow reruns the first two resolutions and the null comparison. The optional [chart](figure.py) uses Matplotlib 3.10.8.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -I -B verify.py null
for steps in 2048 4096 8192; do
  for p in 0 1; do
    for sign in -1 1; do
      python -I -B verify.py "$steps" "$p" "$sign" || exit 1
    done
  done
done
~~~

To generate a full table, give [spread.py](spread.py) the three numbers and a path of the form `$work/$steps-$p-$sign.npz`. After all four runs at one resolution, run `python -I -B analyze.py "$work" "$steps" "$work/table.json"`. No credentials or network access are needed once the input files and dependencies are present.
