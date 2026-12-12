# A radial-coordinate check of the tensor wave

[check.py](check.py) evolves the metric amplitude $H_T$ on a moving radial mesh. It uses exactly the same spherical background and prescribed anisotropic stress as the [null-ray calculation](../tensor.py). Only the background callback is shared. This comparison tests the tensor propagation and interface implementation. It cannot test the background independently or establish that the chosen stress is produced by the source.

## Evolving the unscaled amplitude

Let $H=H_T$, $L=\ell(\ell+2)$ and $f=1+r^2-\mu/r^2$. On each side of the donor use its proper time $s$ as the outgoing null label. In the radial metric

$$
d\sigma^2=-\frac f{C^2}ds^2-\frac2C\,ds\,dr,
\qquad b=\frac f{2C},\qquad J=H_s-b H_r ,
$$

partial derivatives hold the other coordinate fixed. In the empty interior $\mu=0$ and $C=\sqrt{1+R^2+v^2}+v$, where $R$ is the donor radius and $v=R'$. The gap uses $C$ and $\mu$ interpolated in radius along each outgoing cut. The spherical constraints imply $C_r/C=-\mu_r/(r^2 f)$, so $b_r=(r+\mu/r^3)/C$.

The tensor equation with no distributed tensor stress is $\Box_2 H+3(\nabla r\cdot\nabla H)/r-LH/r^2=0$. In these coordinates it gives

$$
(r^{3/2}J)_r=\frac32\sqrt r\,bH_r-\frac{L}{2C\sqrt r}H .
$$

An integration by parts on each interval gives the update along an outgoing cut,

$$
\left[r^{3/2}J-\tfrac32\sqrt r\,bH\right]_{r_1}^{r_2}
=-\int_{r_1}^{r_2}\left[\tfrac32\sqrt r\,b_r+
\frac{3b}{4\sqrt r}+\frac{L}{2C\sqrt r}\right]H\,dr .
$$

The code uses Simpson quadrature in pairs of cells, integrating the same interpolating parabola to the midpoint. To evolve the field at fixed mesh index $x$, it uses

$$
\left.\partial_s H\right|_x=J+(b+\partial_s r|_x) H_r.
$$

The two meshes map linearly to $[R-.08,R]$ and $[R,a]$, where $a$ is the receiver radius. Radial derivatives use five-point finite differences biased toward the larger-radius side in the interior of each mesh. Time stepping uses fourth-order Runge–Kutta, with background values at half steps obtained by cubic splines in $s$.

## Matching the two surfaces

For any surface $r=r_b(s)$, let $g_b=ds/d\tau_b$ with $\tau_b$ its proper time. Choosing the normal of increasing radius gives

$$
nH=g_b\left[\frac{dH_b}{ds}-2J_b\right].
$$

At the donor $g_b=1$. Continuity of $H$ gives a common tangential derivative. The jump condition $[nH]=-6\Pi$, with gap minus interior as the jump and $\Pi$ equal to the donor channel energy divided by $R^3$, therefore gives $[J]=3\Pi$. One grid point represents both donor traces. The gap equation advances its value. The interior equation supplies an independent estimate of its derivative for a residual check. At the receiver $nH=0$ gives $dH_w/ds=2J_w$. The reported receiver rate is $dH_w/d\tau=2gJ_w$ with $g=ds/d\tau$.

Zero perturbation and zero incoming derivative are used deep in the interior before any possible return from the center. The solver checks the estimated radial distance traveled in the moving interior grid using the largest sampled $b+v$. It also monitors the field in the inner half of the grid. These finite-time checks give no boundary prescription for a later return.

## Analytic wave in empty anti-de Sitter space

Both radial blocks can be tested with an exact $\ell=2$ wave on a fixed geometry. Set $R=a-.04$, $a=\sqrt{1/2}$ and $C=\sqrt{1+R^2}$. The static time is $t=s/C+\arctan r$. With $\mu=0$ take

$$
H(r,t)=\frac{r^2}{(1+r^2)^3}\sin(6t).
$$

Direct substitution solves the tensor equation. Its static radial derivative is $(2/r-6r/(1+r^2))H$, which vanishes at $a$. Impose the exact initial field and inner-edge data with zero donor jump. Evolve to $s=.05$ using twice as many interior cells as gap cells and four time steps per gap cell. The returned amplitude and proper-time derivative are then compared with their analytic values.

| Gap cells | Absolute amplitude error | Absolute rate error |
| ---: | ---: | ---: |
| 16 | $4.17\times10^{-12}$ | $8.69\times10^{-11}$ |
| 32 | $2.66\times10^{-13}$ | $5.63\times10^{-12}$ |
| 64 | $1.67\times10^{-14}$ | $3.59\times10^{-13}$ |
| 128 | $8.88\times10^{-16}$ | $2.24\times10^{-14}$ |

The errors shrink by roughly a factor of sixteen per doubling until roundoff becomes important. That is consistent with fourth-order convergence on this smooth test. The simulated source has a different regularity and the production mesh also interpolates a numerical background.

## Reproduction

Run `python -I -B check.py --research ../.. --output /tmp/radial.json` from this folder. The optional `--steps 2048` or `--steps 4096` selects one background resolution. The coarser production mesh uses 384 radial intervals in the interior and 64 in the gap, the finer one 768 and 128. Each step follows the nonuniform outgoing time labels of the background. The simulation starts in a quiet interval before the stress first acts. The result arrays in [results.json](results.json) follow the angular orders in `ell`. The final-cut amplitude, proper-time derivative and receiver time are `H`, `shear`, and `t`. The diagnostic `jump` compares the two donor time derivatives and `wall` compares the gap time derivative at the receiver with $2J_w$. Both diagnostics use $s$ as the time variable. The final rate is also checked against a quartic fit through the last five amplitudes in receiver proper time.

## Testing the recorded comparisons

For the [two predictions](../prediction.md), the radial solver fits a cubic spline to the receiver amplitude itself against receiver proper time. It differentiates the spline at $\tau=.01375$ to get `epoch`. For `peak_time` and `peak_H` it compares all stationary points in $[.012,.016]$ and both endpoints, selecting the earliest maximum. This extraction uses no precomputed shear values.

Each row below compares a fixed end (sign −1) with a free end (sign +1) on the finer mesh. $p=0$ holds the channel length fixed and $p=1$ scales it with the donor radius. Both rate columns display $10^6\,dH_w/d\tau$. Times are dimensionless in the model.

| $p$ | $\ell$ | Fixed rate | Free rate | Fixed peak time | Free peak time | Free minus fixed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1000 | −7.609 | +9.907 | .01337949 | .01464179 | .00126230 |
| 0 | 1048 | −12.900 | +4.561 | .01329521 | .01399015 | .00069494 |
| 1 | 1000 | −7.571 | +10.053 | .01337594 | .01464476 | .00126882 |
| 1 | 1048 | −12.863 | +4.706 | .01329190 | .01399741 | .00070552 |

**Primary test.** All four comparisons have negative fixed-end and positive free-end rates at the specified time on both meshes.

**Secondary test.** In all four comparisons the fixed-end maximum precedes the free-end maximum by more than $.0004$ on both meshes. The smallest separation exceeds $.0006949$.

Across the five angular orders, both material laws and both end conditions, the largest change under joint mesh refinement was below $1.8\times10^{-8}$ in the rate at the chosen time and $1.1\times10^{-6}$ in peak time. On the finer mesh, the final donor and receiver residuals were below $6.5\times10^{-9}$ and $2.1\times10^{-9}$ respectively. The final derivative from the field history differed from the boundary formula by less than $7.5\times10^{-13}$. The maximum sampled Courant number was below $.401$, the estimated inward travel below $.024$ and the largest final buffer amplitude below $10^{-37}$ on this mesh.

These tests concern an imposed single harmonic and model clock. The mesh checks quantify numerical consistency. They provide neither an astronomical detection nor a statistical significance level.
