# Independent check on a uniform radial grid

[Solver](uniform_delay.py) · [Earlier angular formulation](../HDBLAST_ANGULAR_RESPONSE_20261228/uniform-note.md) · [Source equations](../HDBLAST_ANGULAR_RESPONSE_20261228/model.md)

The solver keeps four radial coefficients, two scalar copies in each angular degree. It evolves $Y=(r/e)^{3/2}\Phi$ and $\partial_rY$ on $r=s+(R-s)x$ with uniform $x$. It uses the previously calibrated material and [quadrature](../HDBLAST_AUTONOMOUS_SOURCE_20261228/alternate.py). The emitter advances total surface energy, phase charge and angular momentum. Its positive clock speed follows from the surface energy. Every Runge–Kutta stage solves the two radial metric constraints and iterates the outer derivative until the scaled correction is below $2\times10^{-12}$.

## Receiving wall

Use receiver proper time and let $k=\dot R/R$. At each wall face let $S=(U-\nu)\Phi$ be the incident characteristic in terms of the wall velocity and outward normal. The local memory amplitude is $x_m=X/R^{3/2}$. Let $d$ be the pressureless delayed heating density for **both** faces. The uniform scheme uses
$$
\begin{aligned}
 \dot x_m&=\sqrt{2\gamma} S/2-(\gamma+3k/2)x_m, &
 L&=S-2\sqrt{2\gamma}x_m, & (U+\nu)\Phi&=\eta L,\\
 H_d&=(1-\eta^2)|L|^2/2, &
 \dot d&=fH_d-3kd-\mathcal L, &
 \frac{d(R^4\rho)}{d\tau}&=R^4[(1-f)H_d+\mathcal L].
\end{aligned}
$$
Here $h$ is the decay rate and $f$ is the fraction delayed. With no cap $\mathcal L=hd$. With cap parameter $c$ use
$$
 \mathcal L=\min\left\{hd,\frac{c k}{R^3} [1-(2/R)^4]^4\right\}.
$$
A callable cap replaces $c[1-(2/R)^4]^4$ by the supplied nonnegative function of $R$ everywhere, including the integrated radiation equation below. This is the release rate per area for both faces, so the actual pressureless energy per solid angle is $Y_{\rm res}=R^3d$ and the released power per solid angle is $R^3\mathcal L$. When $f=1$ on a saturated interval, the radiation equation reduces to $d(R^4\rho)/dR=c[1-(2/R)^4]^4$. Even then a different stored component changes the gravity.

Both stores enter the expanding-branch junction with total density $9/8+\rho+d+2|x_m|^2$. Only the radiation component supplies the positive pressure $\rho/3$. The run starts with both stores and radiation zero. When $\gamma=0$ the reflected characteristic is $\eta S$. When $f=0$ there is no delayed heating reservoir.

The temporal junction is integrated independently from the expanding root. The receiver mass derivative uses the moving-endpoint bulk law. The net incoming energy is reconstructed from the field derivatives at the iterated boundary and compared with expansion work plus the energy in the stores and the assigned radiation. The copy rotation balance compares the source charge plus the gap integral plus the cumulative transfer to the receiver. The transfer is a required sink or compensating current. The model has no microscopic implementation for it.

The earlier bilinear check between degrees applies after replacing the outgoing factor $(1-\eta)S/2$ in the receiver term by $-\nu\Phi$. This follows directly from the actual endpoint flux $[(H+R')\Phi_r-\Phi_u]_R=C\nu\Phi$ where $C=d\tau/du$. No assumption that the wall returns the instantaneous waveform enters this check.

## Numerical outputs

Use Python 3.12, NumPy and SciPy with assertions enabled. Running `python3 -IB uniform_delay.py` reproduces the no-storage case for the two angular preparations at 160 cells. The solver uses RK4 with a moving-grid Courant number of 0.54. The source-age step is capped at 0.00025, reduced to 0.000025 from age 0.21 for the larger disturbances in material A. The cap also resolves the faster proper-time rate with at least ten steps per local decay time. The optional refinement divisor reduces all step bounds.

`run(cells, spring, eta, seed, gamma=0., fraction=0., rate=0., end=.42, degree=5, refine=1, cap=None)` returns an array with one row per accepted state. Energy entries are per solid angle. Receiver energies include both faces. Charge transfers refer to one side.

| Zero-based columns | Quantities in order |
|---|---|
| 0–5 | Source age, internal angle, its derivative in source age, source radius, receiver radius, radiation density |
| 6–9 | Bilinear residual, bulk part of that identity, angular momentum, outer mass residual |
| 10–14 | Potential, clock speed, maximum radial partner norm, dimensionless potential displacement, receiver age |
| 15–19 | Energy in all-pass memory, delayed heating reserve, cumulative incident energy, cumulative reflected energy, expansion work |
| 20–23 | Energy residual, charge residual, cumulative transferred charge, receiver expansion-rate residual |
| 24–26 | Expansion rate, actual released power per solid angle, cap binding flag including equality |

`ratios(history)` uses cubic interpolation of radiation density as a function of receiver radius on the actual computed interval. It divides all samples by the value at radius 3. The comparison at five radii does not constrain the full waveform.

## Limits of a density match

A saturation test uses $hY_{\rm res}-k b(R)$, where $b(R)$ is the specified release coefficient. Positive margins at sampled radii support the proposed branch. Check the entire history back to launch. If the cap fails briefly before radius 3, subsequent saturation leaves a constant offset in $R^4\rho$ and can spoil even a normalized match. Equality at the initially empty state alone is inconclusive. An RK stage or a short excursion between stored samples need not appear in a list of accepted states.

Even exact density agreement does not determine the receiver geometry. With tension $T=9/8$, total stored density $\delta=2|x_m|^2+d$, $\sigma=T+\rho+\delta$ and normal pressure $P$ on one face, eliminating the mass from the temporal junction gives
$$
 \frac{d(R^4 k^2)}{dR}=2 R^3[-\sigma^2+(3T-\rho)\sigma-2-R^{-2}-2P].
$$
Indeed $d(R^4k^2)/dR=2R^3(2k^2+\dot k)$ on the expanding branch. Substitute $\dot k=R^{-2}-2m_R/R^4-\sigma(4\rho+3\delta)-2P$ and $k^2=\sigma^2-1-R^{-2}+m_R/R^4$. Thus on an interval with common **absolute** radiation density,
$$
 \frac{d(R^4\Delta k^2)}{dR}
 =2R^3[(T-3\rho-\delta_A-\delta_B)(\delta_A-\delta_B)-2(P_A-P_B)] ,
 \qquad \Delta k^2=k_A^2-k_B^2 .
$$
Agreement in expansion as well would require the bracket to vanish throughout the interval and the rates to agree at one radius. A free choice of the normal pressure is generally unavailable in the coupled scalar evolution.
