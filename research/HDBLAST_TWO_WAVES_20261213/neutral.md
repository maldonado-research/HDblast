# A second wave stops the scalar in the current-free model

A classical wave at harmonic 12 with one thousandth of the initial wave energy makes the scalar turn back near **16% of the distance to the crest** in both pulses. At the turn harmonic 12 carries about 93% of the shell's excitation energy. The shell itself is still contracting. This is a control experiment on the assumed spectrum. We suppress particle currents in both waves so that we can isolate the cost of sharing a scalar drive. A direction orthogonal to the trial charge could keep harmonic 12 free of its current. Here that independence is assumed. A higher harmonic of the same charged field would generally drive a current.

## What is shared

Start at contact and take $s=\lambda t$ with $\lambda=452540941.06380904$ and $t$ the proper shell time in units of $L$. We use the supplied incident amplitudes $j(t)$, linearly interpolated, with no feedback on the emitting source. Use the [Cloud 8 shell equations](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/model.md#coupling-to-the-contracting-shell) with the particle trace set to zero. Let $a_0$ be the contact radius, $\alpha=a/a_0$, $u=\dot\phi$, $D=2b_sj-b_s^2u-V_\phi$ and $B\simeq5.20136\times10^9$. Dots denote derivatives with respect to $t$. We absorb the Cloud 8 factor $\sqrt\epsilon$ into the wave amplitudes here. Each mode contributes its spatial mean energy and scalar source. With $n=3,12$,

$$
\dot x_n=\frac{n}{a}y_n,\qquad
\dot y_n=\left(Bu-\frac{n}{a}\right)x_n,\qquad
r_n=\frac{x_n^2+y_n^2}{2\alpha^4},
$$

$$
\dot u=D-3Hu-\frac B{\alpha^4}\sum_n x_n y_n,\qquad
e=V+\frac{u^2}{2}+\sum_n r_n.
$$

The two growing helicities are orthogonal in the spatial average. A fraction $f$ of the fixed seed energy $10^{-60}$ goes to harmonic 12 and the rest to harmonic 3, with $x_n(0)=\sqrt{2r_n(0)}$ and $y_n(0)=0$. All densities are in units of $6M_4^2/L^2$.

**An impulse check independent of the energy balance** follows by multiplying the scalar equation by $\alpha^3$ and using the first wave equation. Since $u(0)=0$,

$$
\alpha^3 u + a_0 B \sum_n\frac{x_n^2-x_n(0)^2}{2n}
=\int_0^t\alpha^3 D\,dt'.
$$

The identity stays regular at the turn. It still holds if currents enter only the electric equations and the same scalar source is retained. For $f=.001$ the magnetic term of harmonic 12 alone accounts for the integrated impulse to numerical precision at the turn, even though most of the wave energy is electric. The current-free energy checks use

$$
\alpha^4r_n-r_n(0)=\int_0^t Bu x_ny_n\,dt',\qquad
e-e(0)=\int_0^t\left[j^2-(j-b_su)^2-H\left(3u^2+4\sum_n r_n\right)\right]dt'.
$$

## What fails first

The [Cloud 9 spectral comparison](https://doi.org/10.5281/zenodo.25138060) set a lower envelope for the scalar speed through $s=735996$. With $f=.001$, both trajectories cross below that envelope well before the waves catch the scalar kinetic energy on the main rise. The first scalar turn comes after that deadline for pulse 0 and just before it for pulse 1.

| Quantity at $f=.001$ | Pulse 0 | Pulse 1 |
|---|---:|---:|
| Time $s$ of peak speed | 595265.53 | 614550.76 |
| Peak speed | .156811 | .155878 |
| Peak kinetic density | .0122948 | .0121490 |
| First exit below speed envelope, $s$ | 717701.89 | 711183.26 |
| Wave 12 density at exit | .00024333 | .00024037 |
| Wave and kinetic equality on main rise, $s$ | 734828.23 | 728370.67 |
| First downward zero of $u$, $s$ | 742135.04 | 735680.68 |
| Scalar position at the turn, crest at .0012 | .000191804 | .000190684 |
| Wave 12 density at zero | .01204232 | .01202611 |
| Wave 3 density at zero | $7.60\times10^{-26}$ | $7.92\times10^{-26}$ |
| Total density at zero | .01291334 | .01288759 |
| Integrated incident flux to zero | .01295170 | .01296222 |
| Integrated reflected flux to zero | .00003927 | .00007551 |
| Compression gain to zero | $9.10\times10^{-7}$ | $8.77\times10^{-7}$ |

In both runs the total wave density is greatest at the zero over the sampled interval. With only harmonic 3 the speed remains positive through $t=.002$ ($s=905081.88$), ending at .151926 and .151802 with wave densities of $1.48\times10^{-18}$ and $2.92\times10^{-18}$.

### Sensitivity to the initial magnetic split

Entries show the first downward zero of $u$ in $s$, rounded to the nearest unit. A dash means no such zero by $t=.002$. Among the tested fractions, only those at or above $10^{-4}$ crossed below the speed envelope by its deadline.

| $f$ | Pulse 0 | Pulse 1 |
|---:|---:|---:|
| 0 | — | — |
| $10^{-18}$ | — | — |
| $10^{-15}$ | 880363 | 873927 |
| $10^{-12}$ | 845701 | 839268 |
| $10^{-9}$ | 811109 | 804672 |
| $10^{-6}$ | 776585 | 770139 |
| $10^{-4}$ | 753609 | 747158 |
| $10^{-3}$ | 742135 | 735681 |
| $10^{-2}$ | 730670 | 724210 |
| .1 | 719211 | 712741 |
| 1 | 707756 | 701273 |

These are classical sensitivities. For perspective, take one free excitation of energy $n/(a_0 L)$ on a full three-sphere of volume $2\pi^2(a_0L)^3$. Its mean density in shell units at $n=12$ is $n/(12\pi^2M_4^2L^2a_0^4)\simeq5.45\times10^{-64}$. Thus $f=.001$ represents only about 1.83 free quanta by that comparison. The smallest trial seeds lie far below one. Establishing the initial spectrum, quantum evolution and coupling to charged matter remains essential.

## Why the turn time depends logarithmically on the seed

For a local comparison freeze $a=4.7$, drop $D,H$ and harmonic 3 and write $x=x_{12}$ and $k=12/a$. The conserved impulse is $U=u+Bx^2/(2k)$. The resulting cubic oscillator has an exact separatrix for $\omega^2=k(BU-k)>0$,

$$
\ddot x=\omega^2x-\frac{B^2}{2}x^3,\qquad
x=\frac{2\omega}{B}\operatorname{sech}[\omega(t-t_p)],\qquad
u=U-2(U-k/B)\operatorname{sech}^2[\omega(t-t_p)] .
$$

The wave and scalar kinetic energy sum to $U^2/2$. On the rising branch, for $U>2k/B$, the time left to the magnetic maximum is

$$
T(u)=\frac{\lambda}{\omega}\operatorname{arcosh}\sqrt{\frac{2(U-k/B)}{U-u}} .
$$

Taking $U=.155$ from the approximate impulse near the simulated turns gives $T(U/\sqrt2)-T(0)=7316.48$ in $s$. The two measured intervals from energy equality to the turn are 7306.80 and 7310.01 for $f=.001$. All 18 turns agree with this estimate to within 0.8%.

On the early exponential tail $x\propto\sqrt f\exp(\omega t)$ at fixed launch conditions. A tenfold increase in seed density should advance the turn by about $\lambda\ln(10)/(2\omega)=11483.59$ in $s$. Adjacent stalling runs give 11455–11554 per decade. This is a local timing estimate informed by the simulations. The full shell has a changing drive and the pure magnetic launch lies off the separatrix.

## Reproduction and limits

Run **python -I -B neutral.py** alongside the unpacked Cloud 9 and nested Cloud 8 inputs. The [solver](neutral.py) compares all 66 trajectories against the [event records](neutral.json). The main calculation uses an eighth-order DOP853 step across each interval of the combined incident and envelope grids. A bracketed event search repeats fractional steps. The startup limits are checked at grid points, then adjacent samples are tested against each block's lower bound. This numerical test does not certify the complete intervals.

Halving every step shifts event times by less than $10^{-6}$ in $s$ and endpoint wave 12 densities by less than $10^{-13}$. Switching from 16384 to 8192 launch steps moves turns by less than .03, envelope crossings by less than .07 and endpoint wave 12 densities by less than $2\times10^{-8}$. Absolute residuals of the impulse, total energy, individual wave work, shell junction and incident quadrature checks stay below $10^{-13}$ in model units. These checks concern numerical consistency. The control ends at the first scalar turn or the deadline and does not establish irreversible heating, a complete cosmology or an origin for the incident pulse.
