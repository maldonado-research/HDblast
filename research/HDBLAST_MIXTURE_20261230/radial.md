# Does the bulk derivative agree with the wall calculation?

[Six comparisons](radial.csv) · [Profile extraction](profiles.py) · [Calculation](radial.py)

**All four estimates of the normal derivative of one third of the bulk trace are positive at all 5,732 samples.** The largest discrepancies occur near radius 4.2. The two grids differ in time step as well as radial spacing. These checks use a single evolution per drive and grid with several ways of evaluating the derivative. They do not give an error bound on the continuum solution.

## Conventions

Use the outgoing null coordinates of [SUPPLY](../HDBLAST_SUPPLY_20261230/checks.md). The radial metric is $-bH\,du^2-2b\,du\,dr$. Here $b$ is the array **a** in the solver. Write $C=d\tau/du$, $k=d\ln R/d\tau$, $\sigma=9/8+\rho$. The wall velocity and the normal pointing from the interior to larger radius are

$$
 U=(1/C,Rk),\qquad n=(-1/C,R\sigma).
$$

Thus $nR=R\sigma$, the signed acceleration is $a=\sigma-3(\rho+p)$, and the one-face energy current $j=-T(U,n)$ is positive for energy entering the receiver. The localized shell matter and cosmological constant are excluded from the bulk trace $L$. Put $s=L/3$. With $v=U\Phi$, $N=n\Phi$, $\Lambda=\mathrm{diag}(63,63,35,35)$ and $A=\Phi^T\Lambda\Phi/R^2$, its wall value is

$$
 s=(|v|^2-|N|^2-A)/2 .
$$

Here $E$ and $P$ are the energy density and normal stress of the scalar, and $t$ denotes one of the three equal tangential stresses. Then $j=-v\cdot N$, $E=P+A$ and $t=s+A/3$.

## Interior test

[profiles.py](profiles.py) reruns the last feedback iteration. It adds diagnostic outputs for the wall and twelve inward cells. The first 39 observables stay identical to the accepted histories for the six runs tested. Use $q=\partial_r\Phi$ at fixed $u$ and the outgoing characteristic $W=2\partial_u\Phi-Hq$. Contracting the gradient with the inverse metric gives

$$
 s=-\tfrac12|\nabla\Phi|^2
   =\tfrac12(q\cdot W/b-\Phi^T\Lambda\Phi/r^2).
$$

Use the evolved wall value for the first point and the interior expression at its neighbors. The difference at the wall between this choice and using the integrated radial field there is recorded in **max_edge**. The matter closure for $q$ there differs from the extrapolation used earlier in the metric quadrature.

Let $r_e$ be emitter radius and $J$ the number of cells. The inward cell index is $y=J(1/r-1/R)/(1/r_e-1/R)$. At the wall and fixed $u$,

$$
 \partial_y=-d(U+n),\qquad d=R(1/r_e-1/R)/[J(\sigma+k)] .
$$

Hence $s_n=-\partial_y s/d-\dot s$. Use a cubic spline of $s(\tau)$ along the wall for the dotted term. A six-point one-sided stencil for $\partial_y s$ has weights $(-137,300,-300,200,-75,12)/60$. We selected it after inspecting several stencil lengths. A shorter version uses $(-11,18,-9,2)/6$. For a third calculation, at index $i$ evaluate the field by a cubic spline in $\tau$ at $\tau+i d$. This curve is tangent to $-n$ up to the factor $d$ at the wall. Applying the shorter weights and dividing by $-d$ now needs no separate wall time derivative.

## Comparison

The scalar wave equation in the wall frame gives the fourth estimate

$$
 s_n=v\cdot\dot N-N\cdot\dot v-a(|v|^2-|N|^2)+3kj+3\sigma|N|^2
 -2\Phi^T\Lambda N/R^2+\sigma A .
$$

Use a cubic spline for $\dot N$. Direct drive and loading both vanish in the buffered interval. The wall equation there gives $\dot v=-20N-3kv-64\Phi-\Lambda\Phi/R^2$.

| Grid | Largest difference from wall formula | Largest relative difference | Largest difference for shorter stencil | Largest difference on normal tangent |
|---|---:|---:|---:|---:|
| Pilot | 0.0033324 | 11.14% | 0.0043426 | 0.0030722 |
| Mesh | 0.0018329 | 5.68% | 0.0024302 | 0.0019346 |

Bounds in this table round the sampled maxima upward. All four methods give $-a-s_n/(2s)<-12.24$ at the sampled nodes.

## Reproduction

Set SUPPLY to the original HDBLAST_SUPPLY_20261230 directory with its sibling studies present. Use its JAX environment. Skip the first command if the saved histories from collect_wave.py are already available. CACHE and RAW are writable directories. The optional **--samples field.csv** exports the complete set of samples.

~~~sh
python3 -B "$SUPPLY/collect_wave.py" "$CACHE" pilot mesh
python3 -B profiles.py "$SUPPLY" "$CACHE" "$RAW"
python3 -IB radial.py "$RAW" --stress "$SUPPLY/stress.csv" --summary radial.csv
~~~
