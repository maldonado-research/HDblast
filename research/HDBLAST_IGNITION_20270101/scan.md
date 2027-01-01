# Two limits on the same length scale

[Entropy and amplitude conventions](ruler.md) · [Data](scan.csv) · [Reintegrate](scan.py)

**More expansion can make the launch problem harder.** For a fixed scale observed today, a larger present radius puts more wavelengths around the sphere. They must fit around the same initial radius in bulk units. A large sphere can look nearly flat today while its short modes demand initial momenta beyond an assumed cutoff.

## A useful necessary condition

Choose two illustrative screens, present curvature magnitude $K<10^{-3}$ and initial momentum $\chi(k)=p_i(k)/M_5<1$ through $k_h=0.20$ per Mpc. The first is a target, the second a test of initializing every mode at launch within a proposed effective description. Neither is a direct exclusion from data. The [identity](ruler.md) implies at fixed $\ell=\bar M_4 L$

$$
 \left(\frac{k_h c}{2H_0\ell^{2/3}}\right)^2<K<10^{-3},
 \qquad
 \ell>\left(\frac{k_h c}{2H_0\sqrt{10^{-3}}}\right)^{3/2}
 \simeq 1.58\times10^6 .
$$

No choice of entropy history opens the interval **at a smaller fixed length**. Changing the entropy history can move the length selected by the scalar calibration. A later time for setting the state, a different bulk gravity normalization or a different initial radius changes this test.

## Changing the trajectory

We searched for a counterexample to the idea that every such pulse must fail these two screens. We varied the width $f$, adjusted $A$ to put the first descent through zero near $N=63$, then varied $A$ on either side of the desired interval. These are selected examples. Each row repeats the full evolution and recalibrates $\ell$ at the pivot using the cold scalar ansatz. Keep $D=0.1$ and $\delta=\Gamma=0.05$. The reference row is from [the main trajectory](ruler.csv).

| $f$ | $A$ | Accelerating e-folds | $\ell/10^6$ | $10^3 K$ | $\chi(k_h)$ | Outcome |
|---:|---:|---:|---:|---:|---:|---|
| .050 | .552000 | 64.526 | 1.356 | .0133 | 9.603 | Momentum too high |
| .050 | .551773 | 62.766 | 1.356 | .448 | 1.652 | Momentum too high |
| .030 | .516328 | 62.069 | 2.246 | 1.019 | .782 | Curvature too high |
| .030 | .516336 | 62.186 | 2.246 | .806 | .880 | Passes both |
| .030 | .516348 | 62.362 | 2.246 | .567 | 1.049 | Momentum too high |

For the middle narrow case the unused mass per face is 1.5561. The launch scale reaches $\chi=1$ at about 0.2274 per Mpc. A change of only $-0.00155\%$ or $+0.00232\%$ in impulse reaches the adjacent failed examples. This is a sensitivity test, with no proof of monotonicity, allowed interval endpoints, prior probability or uniqueness. At those widths, even the successful initial momentum is uncomfortably close to the assumed limit. Requiring an order of magnitude of separation would raise the necessary length by $10^{3/2}$.

The cold slope near 0.962 and the conditional temperature ratio $T/H_{\rm phys}\simeq9.81$ change little across the rows. The density normalization is fitted to one number. Large changes in the fluctuation prescription are plausible at this temperature. In particular the [noise calculation](ruler.md) cautions against reading the fitted length as a measurement. These tests do not establish a viable CMB spectrum, higher-dimensional origin or uniqueness against ordinary four-dimensional plateau inflation.
