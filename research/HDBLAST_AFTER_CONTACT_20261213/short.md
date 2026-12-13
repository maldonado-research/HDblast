# A short pulse can leave many more excitations than a local rate predicts

**A compact electric pulse with zero final impulse produces over 90 times the number obtained by integrating a local constant-field rate.** At half its reference strength the ratio exceeds 48,000. These conservative lower bounds compare final particle counts in a prescribed homogeneous flat-space example. The peak fields in the two examples overlap the range of the [earlier broad pulses](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_PAIR_SOURCE_20261213/opposite.md), where the same counting rule was accurate for the specified long, well-separated passages. Duration and pulse shape matter.

## Setup

Use the units of the earlier comparison, with $q=.303$, $\mu\in[.286,.287]$, constant mass, no magnetic field, and the incoming vacuum. At longitudinal momentum $k$ and transverse magnitude $\ell$ each spin block evolves with
$$
 H=(k+A)\sigma_z+\rho\sigma_x,\qquad \rho^2=\mu^2+\ell^2,\qquad
 \omega=\sqrt{k^2+\rho^2}.
$$
Set $a=.08$, $T=8$ and $0<h\le1$. Prescribe
$$
 A(s)=ah\sin^4(\pi s/T)\quad (0\le s\le T)
$$
and zero outside. The electric field $A'$ integrates to zero and has peak magnitude $\beta h$ with $\beta=3\sqrt3\pi a/(4T)\simeq .04081$. The field and its derivative vanish at both endpoints. Take any spherical momentum cutoff $K\ge .36$ in the same units. Write $F$ for the exact transition probability between opposite energy levels from $0$ to $T$. Count both charges and both spin states. With $r^2=k^2+\ell^2$, the final number and excitation energy densities are
$$
 n=\frac{q^2}{\pi^2}\int_{r\le K}F\,dk\,\ell\,d\ell,\qquad
 D=\frac{q^2}{\pi^2}\int_{r\le K}\omega F\,dk\,\ell\,d\ell.
$$
Counting pairs instead of individual particles divides both number estimates by two, leaving the ratio unchanged.

## A bound for finite pulse strengths

In the interaction picture for $H_0=k\sigma_z+\rho\sigma_x$, the perturbation has norm $|A|$. Unitarity gives $\|U_I(s)-I\|\le\int_0^s |A|$. Inserting this bound in the integral equation after subtracting the first-order term bounds the operator remainder by $(\int_0^T |A|)^2/2=(.24h)^2/2$. Since the off-diagonal magnitude of $\sigma_z$ in the energy basis is $\rho/\omega$,
$$
 \sqrt F\ \ge\ \frac{\rho}{\omega}
 \left|\int_0^T A(s)e^{2i\omega s}\,ds\right|-\frac{(.24h)^2}2.
$$

On the subset $r\le.36$, $|k|\le.7r$, we have $\rho/\omega>.835$ and $\omega<.461$. Centering the pulse gives the integral magnitude $ahT |B(2\omega T)|$ where
$$
 B(z)=\int_{-1/2}^{1/2}\cos^4(\pi v)\cos(zv)\,dv.
$$
This function decreases on $[0,2\pi]$ since $v\sin(zv)\ge0$, and $B(2\pi)=1/4$ by orthogonality. For larger arguments we use
$$
 |B'(z)|\le\int_{-1/2}^{1/2}|v|\cos^4(\pi v)\,dv
 =3/32-1/(2\pi^2)<.044.
$$
As $2\omega T<2\pi+1.1$, the transform factor exceeds $.2$. Thus
$$
 \sqrt F>(.835\cdot.2\cdot.64-.24^2/2)h,\qquad F>.006h^2 .
$$
The measure $dk\,\ell\,d\ell$ of the subset is $1.4(.36)^3/3$ by spherical coordinates. Discarding the nonnegative contribution of all other modes yields
$$
 \boxed{n>1.215\times10^{-6}h^2,\qquad D\ge\mu n>3.475\times10^{-7}h^2.}
$$
Both bounds refer to final excitations relative to the original vacuum. With the electric field zero at both ends, a constant current subtraction proportional to the time derivative of that field contributes zero net work.

## Comparison with a specified local rate

Treat each crossing as fresh and integrate the usual leading constant-field particle count over all momenta. Define the integrand as zero where $A'=0$. Then
$$
 n_{\rm loc}=\frac{q^2}{2\pi^3}\int_0^T |A'|^2
                 \exp(-\pi\mu^2/|A'|)\,ds
 < \frac{5q^2 a^2}{16\pi T}h^2 e^{-6.295/h}.
$$
This uses $\int_0^T |A'|^2 ds=5\pi^2a^2 h^2/(8T)$ and $\pi\mu^2/\beta>6.295$. Consequently
$$
 \frac n{n_{\rm loc}}>90\exp\!\left[6.295(1/h-1)\right].
$$
For $h\le1/2$ the ratio exceeds 48,000. The [arithmetic checks](short.py) use rational bounds and a positive Taylor sum for the exponential. The rapidly rising ratio compares a polynomial lower bound with an exponentially small estimate. It does not imply a large absolute energy at weak fields.

This test uses a prescribed field with appreciable Fourier weight at the energy gap. The short pulse is outside the slowly varying regime where a local rate would be expected to work. The result supplies a test for particle production models. It does not establish heating, a large energy transfer in a self-consistent shell or a cosmological origin.

## Numerical cross-check

[Direct integration](short_numeric.py) evolves the two-component spinor in the unperturbed energy basis at each Gauss node. The mass is 0.28611890789888017. Compare 32 and 48 points per coordinate in radius and direction cosine with relative ODE tolerances of $2\times10^{-10}$ and $10^{-11}$ respectively. The two runs agree within $10^{-7}$ relative for these number and energy integrals. The all-momentum local estimate is the same at each cutoff.

| Strength $h$ | Cutoff $K$ | Numerical count | Numerical energy | Count / local estimate |
|---:|---:|---:|---:|---:|
| 1 | 0.36 | 6.14147 × 10⁻⁶ | 2.37315 × 10⁻⁶ | 910.24 |
| 1 | 4 | 1.74290 × 10⁻⁵ | 9.37445 × 10⁻⁶ | 2,583.20 |
| 0.5 | 0.36 | 1.55583 × 10⁻⁶ | 6.01122 × 10⁻⁷ | 655,891 |
| 0.5 | 4 | 4.38053 × 10⁻⁶ | 2.34754 × 10⁻⁶ | 1,846,704 |

These are finite-cutoff examples. The rigorous inequalities above use neither this numerical quadrature nor an extrapolation of it. For prior work on the regime of the approximation see [momentum spectra](https://arxiv.org/abs/1811.01419) and [total yields](https://arxiv.org/abs/2012.10751). The failure of a local estimate for rapidly changing fields is a known issue. The particular lower bounds here are for the displayed waveform and normalization.
