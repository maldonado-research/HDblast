# First arrival and energy transfer across the deeper vacuum gap

A radial light front sent at the earliest allowed instant reaches the receiver at proper time **0.91157641**, when its radius has contracted from 2 to **1.78017652**. Light from a passive point at the original, shallow radius on the same initial slice would arrive at **0.00200200**. The earliest arrival is about **455 times later** when the full source energy gravitates on an ordinary shell in this geometry. The estimate applies to the first possible contact, before any incoming radiation changes the receiving shell. A separate calculation traces arbitrarily weak radiation from a pressureless massive source. At most **33.333%** of its emitted local energy per unit solid angle reaches the receiver on the exterior radial rays in that calculation. [Numerical records](results.json) · [Earlier signed energy bound](../../HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/emitter.md)

## Initial data and the earliest signal

Use dimensionless AdS length one. The neutral five-dimensional Schwarzschild–AdS vacuum gap has static coordinates $(T,r)$ and lapse $f(r)=1+r^2-4/r^2$. The source and receiver launch at $T=0$, at rest, with zero pre-existing radiation in the gap. Positive source stress, ordinary junction orientation, nonnegative inner mass and unit conversion from oscillator energy to gravitational surface energy limit the initial radius of a source carrying $E=0.9781151496823585$ to $R_0=1.277130131382365$ or less. The limiting source has zero inner mass. The empty, critical-tension closed receiver with exterior mass four follows $a^2=4-\tau^2$ on its contracting branch, with $\tau$ its proper time. This follows from $\dot a^2=4/a^2-1$ and $\ddot a=-4/a^3$, including at its initial rest point. [Parent normalization](../../HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/results.json)

For an outward ray the retarded time $u=T-r_*(r)$ is constant, where $dr_*/dr=1/f$. It increases with proper time along each external timelike trajectory. At launch $u=-r_*(R)$ decreases as $R$ increases. Consequently the first ray from the largest allowed radius is the earliest that any causal signal from such a source, activated on or after this slice, can arrive. The front bound is independent of the subsequent source pressure and speed while the gap ahead of the disturbance stays vacuum. An earlier incoming wave or another initial receiver, geometry or energy normalization changes its assumptions. The old-radius point serves only as a timing control for the same receiver.

## Source trajectory and horizon-safe transport

For the pressureless test of the radiation transfer, the source's proper energy $E=\Sigma R^3/\lambda$ stays constant. Its ordinary unsquared junction gives $\beta_s=1/E-E/R^2$ on the gap side, with $\beta_s^2=v^2+f(R)$ and $v=dR/d\sigma$. Differentiating the first integral and continuing through the initial rest point gives $dv/d\sigma=2E\beta_s/R^3-R-4/R^3$. The receiver has $\beta_r=a$. Define the advanced coordinate $V=T+r_*$, whose derivative on either infalling trajectory is $dV/ds=1/(\beta-v)$, with $s$ its proper time. Let $h$ be the positive root of $f(h)=0$, $b^2=1+h^2$, and $\kappa=(h^2+b^2)/h$. A real outward null label and its proper-time derivative are

$$
W=\frac{r-h}{r+h}\exp\!\left[\frac{2b}{h}\arctan(r/b)-\kappa V\right],\qquad
\frac{dW}{ds}=-\kappa\exp\!\left[\frac{2b}{h}\arctan(r/b)-\kappa V\right]
  \frac{r^2(\beta-v)}{(r+h)^2(r^2+b^2)}.
$$

In the exterior $W=e^{-\kappa u}$ for the chosen additive constant in $r_*$. Equating $W_r(\tau)=W_s(\sigma)$ gives the arrival clock. Phase conservation gives $g=\nu_r/\nu_s=d\sigma/d\tau=W'_r/W'_s$. The regular derivative resolves the limiting horizon generator. The source reaches the future gap horizon at $\sigma_h=0.13976071$, equivalent to 33.62576 fast periods. Its horizon generator meets the receiver at $\tau_h=1.56155281$, where $g_h=0.11334078$. Later emission from the source inside this horizon cannot reach an exterior receiver. Reception by a receiver that has itself crossed the horizon would be a separate question.

Source and receiver events occur in the required causal order. Throughout source infall outside the horizon, $-v'\ge h+(4-2E\beta_s(R_0))/R_0^3=:A_0>0$ and $dV_s/d\sigma\le1/\beta_s(h)$. Hence $V_{s,h}\le r_*(R_0)+\sqrt{2(R_0-h)/A_0}/\beta_s(h)<-0.06784$. The receiver starts at $V_{r,0}=0.12566$. Outward exterior rays increase their radius with $V$ between the two surfaces. On the horizon the two events share the same radius and remain distinct in $V$.

## Why every pulse in this test loses local energy

For exterior events put $K=\beta+v>0$, so $g=K_s/K_r$. Write $A(r)=f'(r)/2=r+4/r^3$. The source and receiver equations imply $K'_s=(2E/R^3)K_s-A(R)$ and $K'_r=K_r-A(a)$. Differentiating their ratio, taking account of $d\tau/d\sigma=1/g$, yields

$$
\frac{dg}{d\sigma}=\frac{2E}{R^3}g-1-\frac{A(R)-A(a)}{K_r}.
$$

For $h<R\le R_0<a$ or $h<R<a\le R_0$ in the exterior, $A(R)>A(a)$ whenever $R<a\le2$. Indeed $A$ is strictly convex and $A(R)\ge A(R_0)>A(2)$. Also $2E/R^3\le2E/h^3=1.00251$ rounded upward, and the initial $g_0=0.33332737<h^3/(2E)$. The derivative is negative initially and whenever $g\le g_0$. Thus $g$ decreases throughout the exterior emission interval. For radial, freely propagating photons without emission, absorption or scattering in transit, the spectrally integrated energy per angular element transforms as $dE_r=g\,dE_s$. This bounds the transfer for **every nonnegative emitted test pulse** supported on that exterior interval by $g_h\le E_r/E_s\le g_0$. Luminosity per angular element transforms as $L_r=g^2L_s$. Local instantaneous flux per proper three-area transforms as $F_r=g^2(R/a)^3F_s$. These are local energy and clock comparisons. The corresponding static Killing energy is conserved along each ray.

A constant weak proper luminosity emitted over the first eight donor periods yields $E_r/E_s=0.31211824$ integrated in either clock. Its source duration is 0.03325087 and its arriving duration is 0.10670166. The test follows radial geometric optics in a transparent gap and neglects radiation backreaction on the emitter and receiver. Very low-frequency waves, returns and finite-energy self-gravitating pulses require their own dynamics. [Forward and independent quadrature checks](check.py) · [Ray transfer implementation](transport.py)

## Reproduction

From the containing study directory run `python -I -B ray/check.py --research .. --output /tmp/hdblast-ray.json`. The standard-library implementation advances the dust and advanced clocks with fourth-order Runge–Kutta and brackets the receiver event using a monotone horizon-regular label. Separate quadratures use $y=\sqrt{R_0-R}$ for the dust energy integral and a static retarded-clock integral on the receiver. The output includes a fourfold resolution check, both signed junction and velocity residuals, horizon-limit checks, and the energy balance between the two proper clocks. Source energies and fast-mode frequency are read from the earlier published records.
