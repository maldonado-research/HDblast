# What reaches the shell directly from the emitting surface?

The Maxwell simulation follows both directions of travel and the field that they leave behind. A pulse emitted at the outer surface also has a *direct* component whose arrival time and amplitude we can compute independently of that simulation. We trace inward light rays through its recorded metric and integrate the diagonal part of the incoming Maxwell equation along each ray. This gives a check of wave timing, field units and the clocks at both surfaces. Scattering, electromagnetic fields already in the collar and signals generated at the wall also contribute to the full arriving field. [Ray calculation and checks](check.py)

## Energy in the direct pulse

On the finest moving original geometry, the compact transverse pulse's direct component arrives from **0.01713128 to 0.02314084** after first formation in shell proper-time units. Its central ray arrives at 0.02013605. The ratio of received direct energy to emitted energy is **99.8411%**. The receiving shell is larger than the emitting surface and sees a slight redshift. Together these give a peak direct physical field of **99.4195%** of the emitted peak. At the stored times inside the direct arrival window, the full incoming signal in this one transverse mode differs from the direct wave by at most **0.0503% of the direct peak**. An independent calculation separates the incident radiation's sources over the whole interval. [Numerical ray records](results.json) · [Field origins](../origin/)

The proper emission profile is identical on the two original-launch geometries. The change in the emitting surface's area reduces the emitted proper energy by 0.0000294%. The direct received energy changes by −0.00000451% and the central ray arrives earlier by about $4.9\times 10^{-9}$ time units. These are numerical differences between two modeled histories. For the stronger launch, the source clock already reads 9.94228 when the calculation begins. All external emission has ended by then.

## Two clocks and a direct wave

The radial Gaussian-normal coordinates give the line element

$$
ds^2=-N(t,x)^2dt^2+dx^2+r(t,x)^2d\Omega_3^2 .
$$

The shell is at $x=0$. Its lapse is one, so $t$ is the shell's proper time. The source is at $x=d=0.002$, a fixed proper distance on each slice. Its own clock satisfies $d\tau_s=N(t,d)dt$. Its areal radius $r(t,d)$ can change. Holding a profile fixed on that worldtube means prescribing its physical incoming amplitude as a function of $\tau_s$. The emitted energy for this harmonic scales as $2\int r(t,d)^3|I_s|^2 d\tau_s$. Thus the same clock profile can cost different total energy when the emitting area changes.

Launch an inward radial ray at time $t_e$, and let $T(t_e)$ be its time of arrival. It solves $dx/dt=-N$. Differentiating the flow with respect to $t_e$ gives

$$
T'(t_e) = N(t_e,d)\exp\left[-\int_{t_e}^{T(t_e)}N_x\,dt\right] ,
\qquad
q=\frac{d\tau_s}{dT}=\exp\left[\int_{t_e}^{T(t_e)}N_x\,dt\right] .
$$

The first expression uses $N(T,0)=1$. For example, a small packet of wave crests emitted at proper frequency $f_s$ reaches the shell at frequency $q f_s$. In a static lapse $q=N(d)$.

Let $u=(\partial_t r)/N$. Along the inward ray $d\ln r/dt=N(u-r_x)/r$. The direct incoming field obeys $d\ln I_{\rm dir}/dt=N_x+3N(r_x-u)/(2r)$. Hence, for emission amplitude $I_s$,

$$
I_{\rm dir}(T)=I_s(\tau_s(t_e)) q
\left[\frac{r(t_e,d)}{r(T,0)}\right]^{3/2}.
$$

The direct received energy $2r(T,0)^3 I_{\rm dir}^2\,dT$ equals $q$ times the corresponding emitted energy. For a finite pulse its received-to-emitted energy ratio is the source-energy-weighted average of $q$. Interference prevents adding the direct and scattered *energies* to obtain a total.

## How we tested the expression

A manufactured metric uses $N=1+x/(t+t_0)$ and $r=\exp(ht+kx)$, with $d=0.035$. Its direct-ray arrival time satisfies $(T+t_0)^2=(t_e+t_0)^2+2d(t_e+t_0)$. This tests time variation of both the lapse and the areal radius. The implementation also compares the clock derivative inferred from nearby arrival times to the integral of $N_x$, the directly integrated transport coefficient to the radius law, and the received packet energy to the redshift formula. We integrate each ray at two resolutions. On each recorded radial element we interpolate four Gauss–Lobatto geometry values in space and interpolate linearly in time. The extra trajectories on the stronger launch check the clock while the external source is quiet.

The compact second transverse source begins at outer proper time 6.2516, reaches its peak at 6.2546 and ends at 6.2576. The two early profiles have ended before the modeled interval. The original pulse and the 0.1% stronger pulse each keep their own source normalization. The calculation checks the prescribed compact waveform at all sampled times. For the original launch, it also compares the direct signal against the full incident signal at the saved times within the direct pulse window. [Inherited source shape](../../HDBLAST_POLARIZATION_20261121/fields/waveforms.hpp) · [Full decomposition of the Maxwell field](../)

## Independent tests of the metric

At every saved radial node, including both surfaces, we compare the recorded change in radius with $\int Nu\,dt$. We also reconstruct the five-dimensional mass parameter at the emitter,

$$
\mu_d = r^2\big(1+r^2+u^2-r_x^2\big)\big|_d,
\qquad
\partial_t\mu_d = -4r^3 N\left(P_n u-\Phi r_x\right)\big|_d.
$$

Here $P_n=|I|^2+|O|^2-|B|^2/2$, $\Phi=|I|^2-|O|^2$, and $B=2A/r^2$. We compare the change of the mass calculated from the metric to the proper-time-weighted radiation work and flux at the outer surface. These are separate calculations from the radial reconstruction, which starts from the shell conditions. We normalize the mass mismatch by $\int|\partial_t\mu_d|dt$ so that cancellation between time intervals cannot make the denominator artificially small. The static vacuum test $r=\sinh(x+c)$, $N=\cosh(x+c)/\cosh(c)$ supplies an exact zero-mass control. The projected geometry uses the homogeneous angular part of the electromagnetic stresses. The tests here examine that projection.

| Finest run | Outer mass change from geometry | Outer mass change from radiation | Maximum mismatch divided by gross transfer |
|---|---:|---:|---:|
| Original launch, inherited metric | 244.66793 | 168.31468 | 0.453634 |
| Original launch, responsive metric | 168.32857 | 168.32856 | $5.47\times10^{-8}$ |
| Stronger launch, inherited metric | 8847.77615 | 8854.50775 | 0.00076025 |
| Stronger launch, responsive metric | 8854.58053 | 8854.58125 | $8.26\times10^{-8}$ |

The inherited metric was constructed for charged fluid. Pairing that geometry with kinetic radiation exposes a mismatch between its preassigned mass change and the evolving flux and pressure at the emitter. Updating the geometry with the particle and field stress closes the mass balance. The integrated change in areal radius also agrees with $\int Nu\,dt$ to within $3.5\times10^{-10}$ of the radius over every recorded node and time on both responsive geometries. The mass comparison tests conservation in this finite collar. Its denominator is the gross outer mass transfer over the modeled interval.
