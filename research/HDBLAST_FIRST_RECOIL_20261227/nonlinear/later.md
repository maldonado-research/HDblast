# The work reserve after the ramp

[Coupled equations](README.md) · [Two numerical methods](later.py) · [Thermal supply](supply.md)

**The index 3 solution appears to lose its work reserve near age 0.19627.** Continue the same positive feedback branch through age 0.2, using $w=1$, $\xi=u-0.05$ after age 0.1. The table follows the mathematical solution even after the material test fails. The comparison with index 4 changes the angular content of the source from the start. It does not switch channels in flight.

| Index | First crossing of $V=5\times10^{-6}$ | First zero of $V$ | $10^6 V(0.2)$ |
|---:|---:|---:|---:|
| 3 | 0.19627336 | 0.19738513 | −12.331 |
| 4 | None found | None found | +886.272 |

These are numerical results on a local wedge. The [existence and reserve estimates](README.md) cover indices 1 through 3 on the ramp only. At index 4 the smallest sampled $V$ is about 0.00023215. Neither this comparison nor the ideal controller explains how to produce the wave from the [assumed thermal inputs](supply.md).

## Why the sign changes

For $w=1$ and nonzero trace $W$ the work store becomes
$$
 V=\frac{K W^2}{2}\left[\frac{n^2-1}{e^2}-\left(\frac{-L}{W}\right)^2\right],\qquad
 \frac{-L}{W}=\frac{3b_e}{2e}-\frac{b_e p(u,e)}{W}.
$$
The first contribution to $-L/W$ comes from spherical spreading and the second from the radial profile of the rescaled field on an outgoing null slice. At index 3 the second grows faster in the samples below. The work store vanishes as the sum reaches $\sqrt8/1.8\simeq1.57135$. The positive reserve is exhausted slightly earlier.

| Age | Spreading | Profile | Sum | $10^6 V$ |
|---:|---:|---:|---:|---:|
| 0.100 | 1.13790 | 0.15680 | 1.29470 | 65.05 |
| 0.150 | 1.16762 | 0.26355 | 1.43117 | 105.24 |
| 0.195 | 1.19485 | 0.36927 | 1.56412 | 10.55 |
| 0.200 | 1.19790 | 0.38140 | 1.57930 | −12.33 |

At index 4 the sum reaches about 1.67948 at age 0.2, still below $\sqrt{15}/1.8\simeq2.15166$. The field profile depends on its evolution. An instantaneous change of angular index would need a different initial-value calculation.

## Independent propagation check

Run **OPENBLAS_NUM_THREADS=1 python3 -IB later.py** with NumPy and SciPy.

1. The [inward finite difference method](bondi.py) evolves $p=Y_r$, with $R(0)=2$ and 64, 128 and 256 spatial cells. Use 20 time steps per cell over the full run. The wedge contracts to $R\simeq1.8166$, so the earlier ratio of two time steps per cell can become unstable. The largest absolute mass discrepancy at the moving null section on the finest grid is below $8\times10^{-11}$ for both indices.
2. A second method evolves the unscaled field $\psi$ on Chebyshev points, starts at $R(0)=2.2$ and still has $R>1.94$ at the endpoint. Reconstruct the mass by integrating
$$
 (a m)_r=2ar^3[(1+r^2)\psi_r^2+\lambda\psi^2/r^2],\qquad
 a=a_e\exp\left(\int_e^r 2s\psi_s^2\,ds\right).
$$
Here $\psi_s$ is the radial derivative at fixed $u$. Integrate the unscaled wave equation in radius, using $2v-L=\sqrt{L^2+4J}$ at the wall. On the moving grid $r=e+x(R-e)$ this gives
$$
 2\left.\frac{d\psi}{du}\right|_x =
 (H-xH_R)\psi_r+
 \frac{e^{3/2}\sqrt{L^2+4J}+
 \int_e^r[(3/2)sH\psi_s-a\lambda\psi]\,ds/\sqrt{s}}{r^{3/2}} .
$$
Integrate and differentiate the radial interpolation polynomials directly. Use DOP853 separately on each side of the ramp end, comparing orders 8 and 16 with maximum steps 0.001 and 0.0005. Cubic spline roots estimate the crossings.

At both indices the absolute difference in $V(0.2)$ from the order-16 calculation falls by about four per grid doubling and ends below $2\times10^{-12}$. The two finest methods agree in both index 3 crossing ages within $3\times10^{-10}$. A shorter check to 0.198 with 128 cells, 1980 steps and $R(0)=2.1$ changes the estimates by less than $2\times10^{-8}$. These comparisons test the influence of grid compression, time integration and radial reconstruction. Both codes assume the same boundary model and field equations. Their agreement supplies no rigorous error bound and gives no prediction for a receiving shell.
