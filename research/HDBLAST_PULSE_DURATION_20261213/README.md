# Does pulse duration matter at fixed peak field?

**Yes.** For the same peak electric field and shape, the final particle count from the Dirac equation is about 2,583 times the local constant-field estimate at duration 8. At duration 256 it is about 1.11 times that estimate. The ratio decreases at each of the nine sampled durations. The particle density first falls and then rises. Its smallest sampled value and the smallest sampled energy density occur at different durations.

This numerical follow-up extends the [compact pulse test](../HDBLAST_AFTER_CONTACT_20261213/short.md) in the [after-contact edition](https://doi.org/10.5281/zenodo.25144818). The additional duration sweep is separate from that archive. Only the duration 8 row here has the analytical lower bound from that example. We impose the field in flat space with constant mass. These calculations cannot establish that the shell generates such a pulse or that particles thermalize.

![Logarithmic plots of final number and energy density and ratio to the local estimate across nine durations](duration.svg)

Both axes use logarithmic scales. The lines connect individual calculations. The horizontal dotted line indicates equal predictions. Density columns use their respective model units. Direct particle and energy integrals use a fixed canonical momentum radius of 4. The local estimate integrates over all momenta.

| Duration | Particle number density | Excitation energy density | Number / local estimate |
|---:|---:|---:|---:|
| 8 | 1.74290 × 10⁻⁵ | 9.37445 × 10⁻⁶ | 2583.20 |
| 16 | 8.40060 × 10⁻⁶ | 3.25476 × 10⁻⁶ | 622.54 |
| 32 | 7.17178 × 10⁻⁷ | 2.88711 × 10⁻⁷ | 26.574 |
| 64 | 1.91582 × 10⁻⁷ | 9.52645 × 10⁻⁸ | 3.5494 |
| 96 | 1.55503 × 10⁻⁷ | 9.88612 × 10⁻⁸ | 1.9206 |
| 128 | 1.59319 × 10⁻⁷ | 1.25684 × 10⁻⁷ | 1.4758 |
| 160 | 1.74433 × 10⁻⁷ | 1.65852 × 10⁻⁷ | 1.2927 |
| 192 | 1.94098 × 10⁻⁷ | 2.16868 × 10⁻⁷ | 1.1987 |
| 256 | 2.39439 × 10⁻⁷ | 3.49037 × 10⁻⁷ | 1.1090 |

The local count is proportional to duration for this family. Even where the ratio decreases, the actual count can rise. The table gives no monotonicity theorem between samples or prediction for other shapes.

## What is held fixed

Write $u=s/T$ and set the impulse to $A_T(s)=0.01T\sin^4(\pi u)$ for $0\le u\le1$, zero outside. Every pulse has zero net impulse. Its electric field is $E=0.04\pi\sin^3(\pi u)\cos(\pi u)$, with the same peak magnitude $0.0075\sqrt{3}\pi\simeq0.04081$ and the same shape in $u$. Increasing the duration also increases the maximum excursion of $A_T$ and the integral of $E^2$. This is a comparison at fixed peak, with no constraint on total supplied energy.

Use $q=0.303$, $\mu=0.28611890789888017$, $r=|p|$, direction cosine $v$, $k=rv$, $\rho^2=\mu^2+r^2-k^2$, $\omega^2=k^2+\rho^2$. For each momentum evolve a unit negative-energy spinor with
$$
 i\psi'=[(k+A_T)\sigma_z+\rho\sigma_x]\psi .
$$
Both endpoints have the same energy basis. With $F$ the final positive-energy probability, count both charges and both spin states. The three quantities used here are
$$
 (n,D)=\frac{q^2}{\pi^2}\int_0^K r^2 dr\int_{-1}^1(1,\omega)F\,dv,\qquad
 n_{\rm loc}=\frac{q^2 T}{2\pi^3}\int_0^1 E^2 e^{-\pi\mu^2/|E|}\,du .
$$
At zeros of $E$ the local integrand is zero by continuity. A local approximation can fail for rapidly changing fields. For context see [Sevostyanov et al.](https://arxiv.org/abs/2012.10751) and the [momentum spectrum comparison](https://arxiv.org/abs/1811.01419).

## Integration and checks

The [propagator](pulse.cpp) uses a fourth-order commutator-free Magnus step. In the initial energy basis, up to the sign choice of an eigenvector, $H=\omega\sigma_z+A_T[(k/\omega)\sigma_z+(\rho/\omega)\sigma_x]$. At the two Gauss times in a step let the Hamiltonians be $H_1,H_2$. With $a=1/4+\sqrt{3}/6$, $b=1/4-\sqrt{3}/6$, apply
$$
 e^{-i\Delta s(bH_1+aH_2)}e^{-i\Delta s(aH_1+bH_2)} .
$$
Each factor is evaluated directly as a two-by-two unitary rotation. The [driver](verify.py) uses Gauss–Legendre quadrature in $r,v$. The linked [CSV](estimates.csv) contains 32 runs with node counts, step counts and maximum deviations of spinor norm squared from one. Use the third row of each duration group to reproduce the table.

* The first three rows per duration change time or momentum resolution. For durations 8, 16, 32, 64 and 128 an additional row increases the cutoff to 6. Across those refinements the relative changes of both integrals were below $3\times10^{-7}$. The other four durations were tested only at cutoff 4. No continuum error bound is asserted.
* At nine momenta per duration an independent DOP853 integration in the original spinor basis checks the transition probability. The largest observed absolute discrepancy for $20T$ rotation steps was below $10^{-10}$. These 81 checks do not bound the error of all quadrature nodes.
* At $T=8$ the two integrated values agree with the earlier independent time solver at the same cutoff to better than $2\times10^{-8}$ relative. Small numerical differences and norm drift are diagnostics. They cannot certify a physical production law for the contracting shell.

## Reproduce

Use Linux, g++ with C++17 and OpenMP, Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. From this directory run

~~~sh
python -I -B verify.py
python -I -B verify.py --full
~~~

The [automated check](../../.github/workflows/pulse-duration.yml) runs the first command, which builds in a temporary directory, checks the stored refinements, replays one grid per duration and performs all 81 independent momentum checks. The second command recomputes all 32 grids. [The figure script](plot.py) additionally uses Matplotlib.
