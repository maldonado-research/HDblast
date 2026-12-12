# What do two earlier shell histories add to a short quantum test?

**Changing the imposed pulse shape had a much larger effect than switching between the two interpolated shell histories.** In one mode the final occupation per spin rose from 0.03905 to 0.25559 when we changed how the electric field switched on and off. The largest shift from switching shell histories was less than 0.000000013 across the ten paired comparisons at the finer resolution.

## Which part came from the shell?

We reran both [Cloud 5 launches](https://doi.org/10.5281/zenodo.25134675) with the prescribed instantaneous current $\nu=320000$, harmonic 3 and initial wave density $10^{-60}$. At the first sampled upcrossing of $r_* = 10^{-25}$ we interpolated the radius $a$ and wave amplitudes $X,Y$ using cubic Hermite interpolation with the original equations for endpoint slopes. The threshold counts electric and magnetic energy $(|X|^2+|Y|^2)/(2a^4)$. It excludes the accumulated drain. This diagnostic selects a comparison time $t_*$ only.

Take $L=50\times10^{-6}/(1.973269804\times10^{-16})$ in inverse GeV, $E_0=(\sqrt6\,M_4/L)\sqrt{2r_*}$ with $M_4=2.435\times10^{18}$ GeV, $\Omega=\sqrt{0.303 E_0}$ and $s=\Omega L(t-t_*)$ for dimensionless shell time $t$. We replace the spatial field by a single fixed direction of amplitude $E_0 R(s)g(s)$, using

$$
R(s)=\frac{|Y(t)|}{a(t)^2\sqrt{2r_*}}.
$$

The unmodulated control uses $R=1$. The shell calculation supplies only the root mean square amplitude. The direction, spatial uniformity and switching function $g$ are imposed. The shell does not feel the computed current.

| Pulse, 16,384 steps | Crossing time | $d\log R/ds$ from the equations at the crossing | Width of crossing step in $s$ |
|---|---:|---:|---:|
| 0 | 0.00563569227 | $9.68769\times10^{-6}$ | 442.60 |
| 1 | 0.00563253298 | $9.66175\times10^{-6}$ | 447.24 |

The entire numerical probe from $s=-48$ to $48$ fits **inside one shell step** in both launches at both resolutions. Agreement on these interpolants cannot establish a microscopic electric history.

## Which part came from the switch?

For $T=3$, compare $g_S(s)=\mathrm{sech}^2(s/T)$ with a smooth compact pulse $g_C(s)=b(s/(cT))$. Here $b(x)=\exp[-x^2/(1-x^2)]$ inside $|x|<1$ and zero elsewhere, and $c=1/\int_0^1 b(x)\,dx\simeq1.657138$. Both gates have unit peak and integral $2T=6$ before modulation. Their squared integrals differ, 4 versus 4.88879. This matches peak and impulse while allowing the time spent in strong fields to differ.

For each spin we integrate $i\partial_s\psi=(z\sigma_z+v\sigma_x)\psi$ with $v=\sqrt{(0.000511/\Omega)^2+p^2}$, $p=|p_\perp|/\Omega$ and $dz/ds=R(s)g(s)$. The mean of the initial and final values of $z$ is $k$. This fixes the same momentum convention for asymmetric shapes. We start in the negative eigenstate and project onto the positive eigenstate after the pulse.

| $k/T$ | $p$ | Sauter, $R=1$ | Sauter, pulse 0 | Compact, $R=1$ | Compact, pulse 0 |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.35 | 0.528124 | 0.528124 | 0.526990 | 0.526990 |
| −0.65 | 0.35 | 0.342198 | 0.342195 | 0.463285 | 0.463289 |
| +0.65 | 0.35 | 0.342198 | 0.342201 | 0.463285 | 0.463280 |
| +0.95 | 0.35 | 0.039054 | 0.039056 | 0.255593 | 0.255590 |
| 0 | 0.80 | 0.108168 | 0.108168 | 0.105079 | 0.105079 |

Pulse 0 uses the finer grid. [All occupations and crossing data](window.json) include pulse 1 and both grids. Adding $R(s)$ changed an occupation by at most $4.65\times10^{-6}$. For the two modes at $\pm0.65$ it slightly favored positive $k$ with the Sauter pulse and negative $k$ with the compact pulse. The choice of switch can therefore change even the sign of a small directional difference. These five modes do not give an integrated spectrum, a physical production rate or a thermal distribution.

## Numerical checks

The [replay](window.py) evolves the spinors with DOP853 at relative tolerance $2\times10^{-13}$ and absolute tolerance 0.003 times that value. Increasing both tolerances tenfold changed occupations by less than $2.8\times10^{-12}$. Changing the Sauter half-window from $16T$ to $12T$ changed them by less than $5.0\times10^{-11}$. The unmodulated Sauter results agreed with the exact occupations within $2.1\times10^{-13}$. The maximum squared-norm error was below $1.4\times10^{-12}$. Comparing 8,192 and 16,384 shell steps changed the reported occupations by less than $1.3\times10^{-13}$ on these interpolants. These are numerical differences for the specified tests.

Use the extracted Cloud 5 ZIP after running its prepare.py. Pass that directory to the check.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B window.py /path/to/prepared-cloud-5
~~~
