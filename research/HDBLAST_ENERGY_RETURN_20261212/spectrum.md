# Could a second wavelength fit the same energy budget?

**Even harmonic 12 can make the two prescribed scalar climbs impossible if a second field sees the same pump and no current.** The main calculation retains only harmonic 3. Here we add one independent growing-helicity mode, with a pure magnetic seed at just one percent of the density used for the original seed. We allow the other components of the system to respond. If the scalar speed stays above the specified lower limits, the added wave alone would need more energy than the entire receiver can have.

This is a conditional inconsistency test. A second mode of the *same* charged field can generate its own current. This calculation does not suppress that current by a physical argument. It tests an undamped sector, for example an additional commuting direction orthogonal to the trial charge if one exists. If the added field is absent, has a smaller coupling, is damped, starts sufficiently small or has another phase, this argument need not apply. See the [charged short-wave test](short.md) for a different set of assumptions.

## The hypotheses to test

Use the [Cloud 5 averaged equations](https://github.com/maldonado-research/HDblast/blob/163cc7ef69eec5270ee45000a1972a6e62e83827/research/HDBLAST_WAVE_CURRENT_20261212/study/model.md), with the [Cloud 8](https://doi.org/10.5281/zenodo.25137494) contact clock $s=\lambda t$. Take $452540941<\lambda<452540942$ and $5.201\times10^9<B<5.202\times10^9$. Use one of the two 16,384-step incident signals with its prescribed interpolation and no other external power. Keep $4.69\le a\le4.71$, $-.02\le H\le0$, total initial non-tension density $e(0)\le10^{-50}$, nonnegative scalar potential and nonnegative component energies. The pressure of each component averaged over the three directions must be no larger than its energy density.

The restriction on $u=d\phi/dt$ is explicit. Use $0\le u\le3\times10^{-8}$ for the first 24 units of $s$ and $1.5\times10^{-8}\le u\le1.1\times10^{-7}$ from 24 to 48. Subsequently take $u$ at least the lower value on every block of [pulse 0](lower0.json) or [pulse 1](lower1.json) up to the indicated endpoint. Each row contains the right endpoint in $s$ and the lower speed in units of $10^{-12}$. The first block begins at 48. Blocks share endpoints. The limits were rounded down from 99% of the smallest stored speed in each block of at most 100 time steps. Thus the piecewise linear Cloud 8 velocity meets the conditions. The claim applies to any actual path satisfying these inequalities. This definition does not bound the errors of the incoming simulation.

## A common cap on the entire receiver

In shell units let $F=j^2$ be the incident flux, $P\ge0$ the reflected flux, and $\bar p$ the mean pressure. Internal exchanges with the scalar cancel. In receiver time,

$$
\dot e=F-P-3H(e+\bar p)\le F+0.12e .
$$

Up to $t=.0017$, the bound is $e(t)\le(e(0)+\int F\,dt)/(1-.12\times.0017)<.014$. The [checker](spectrum.py) integrates the square of the signed linear interpolation exactly over the full supplied incident knots, giving a conservative upper bound. Using the entire supply even before it arrives favors the proposed path.

## A lower bound on the extra wave

In units of its initial magnetic amplitude use $X(0)=1$, $Y(0)=0$. In particle time the equations are

$$
X'=c Y,\qquad Y'=d X,\qquad c=\frac{n}{a\lambda},\qquad d=\frac{Bu-n/a}{\lambda}.
$$

The density is $r_n(0)(a(0)/a)^4(X^2+Y^2)$. The radius factor is at least one. For the four tested harmonics, $c<1.2\times10^{-8}$ and $|d|<1.3\times10^{-6}$ over the first 48 time units. The max-norm change in the initial vector is below $.001$ by the exponential series, since $e^z\le1/(1-z)$ for $0\le z<1$. The possible negative contribution to $Y$ on the first 24 units is at most $24(1.001)(1.2\times10^{-8})$. The second 24 units contribute more, from the lower speed and $X\ge.999$. Hence $X(48)\ge.999$, $Y(48)\ge0$.

On each later block let $c_-,d_->0$ be obtained from the radius, speed, coupling and clock bounds. Put $h$ equal to the length of the block and $z=c_-d_-h^2$. The positive system preserves componentwise order. Iterating the integral equation through cubic order gives

$$
\binom{X}{Y}_{\rm right}\ \ge\
\begin{pmatrix}1+z/2&c_-h(1+z/6)\\ d_-h(1+z/6)&1+z/2\end{pmatrix}
\binom{X}{Y}_{\rm left}.
$$

The checker starts from $(.999,0)$ and rounds each nonnegative component down at spacing $10^{-36}$ after every block. It uses rational arithmetic. No growing exponential is extrapolated as a physical nonlinear solution.

| Extra harmonic | Deadline $s$ | Pulse 0 density required, above | Pulse 1 density required, above |
|---|---:|---:|---:|
| 12 | 735996 | .0340 | .123 |
| 16 | 660000 | .100 | .446 |
| 20 | 606000 | .147 | .802 |
| 24 | 576000 | 3.48 | 22.5 |

Here $r_n(0)=10^{-62}$ in each **separate** calculation. Every row exceeds the cap of .014. For example, at $n=12$ even a seed above $4.11\times10^{-63}$ in pulse 0 or $1.14\times10^{-63}$ in pulse 1 suffices for contradiction. At $n=16$ the contradiction occurs before either original electric peak. The trial amplitudes, polarizations, harmonics and deadlines are exploratory choices. A zero classical seed remains zero. The bound gives a way to test a proposed seed spectrum, without deriving one.

There is a stronger check for harmonic 12. At the deadline the last lower speed in each table requires more than .0117 in scalar kinetic density $u^2/2$. The wave and the moving scalar have to fit **at the same time**. With an even smaller magnetic seed $10^{-63}$ the wave alone requires more than .00340 or .0123. Adding the kinetic density exceeds .014 in both inputs. Thus even a thousandth of the original classical seed in this undamped mode would require changing the drive history or another assumption. This comparison does not assign a quantum state to that seed.

The earlier [short-wave obstruction](https://github.com/maldonado-research/HDblast/blob/163cc7ef69eec5270ee45000a1972a6e62e83827/research/HDBLAST_WAVE_CURRENT_20261212/study/short_waves.md) used a much larger harmonic and different hypotheses. Here modest harmonics suffice because the scalar speed is constrained throughout. A multi-mode calculation must split one scalar energy supply among all growing waves and specify which species can damp each mode.

Run the inputs group to regenerate the launch data and verify the lower speed envelopes, then run the comparison with the prepared input archive.

    python -I -B verify.py inputs
    python -I -B spectrum.py
