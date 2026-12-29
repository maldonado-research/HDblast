# How long can the receiver listen?

[Inputs](results.csv) · [Clock bounds](clock.csv) · [Integer check](clock.py) · [Original junction](../HDBLAST_SURFACE_FIELD_20261228/action.md)

A detector in this study uses a fixed gap in **conformal** units. Its proper gap varies as $1/R$. Its delay and duration use $\eta$ with $d\eta=d\tau/R$. Long observation on the cylinder is mathematically possible. On the physical shell there can be a finite amount of conformal time remaining.

## A necessary time limit

Set $x=1/R$. With tension $9/8$ the inherited expanding junction gives

$$
 \frac{dx}{d\eta}=-k,\qquad
 k^2=(9/8+\rho)^2-1-x^2+m x^4.
$$

Here $k=\dot R/R$ in proper time, $\rho$ is wall density above tension in gravitational units and $m$ is the interior mass at either face. As long as the same branch persists with $\rho,m\ge0$, $k^2\ge17/64-x^2>0$ from radius 4 onward. The remaining time is bounded by

$$
 \Delta\eta\ \le\ \int_0^{1/4}\frac{dx}{\sqrt{17/64-x^2}}
 =\arcsin(2/\sqrt{17}) <0.51 .
$$

This limits all subsequent operations taken together, even if the wall survives indefinitely in proper time. A switch of duration 0.40 followed by delays extending to 0.24 and a 0.06 window cannot finish on that branch. A 0.15 switch plus the same 0.30 experiment clears this necessary test. Clearing it alone does not prove sufficient time.

## One conditional continuation

To check sufficiency in a defined model, initialize a separate radiation wall at $R=4$ with the saved $k_4,m_4,\rho_4$. Take equal Schwarzschild–AdS regions with mass $m_4$, zero normal matter stress and zero matter flux. Let the wall above tension have total pressure $\rho/3$. Its density is $\rho=c/R^4$ with $c=256\rho_4$, and its total conformal energy in the oscillator units is $B=c/\xi$, $\xi=10^{-4}$. Differentiating the junction and using the wall energy law gives $\dot k=x^2-2m_4x^4-4(9/8+\rho)\rho$, consistent with the time junction. This comparison matches the instantaneous radius, expansion rate, density and mass. It replaces the remaining bulk waves and surface material. No dynamical transition to this radiation wall has been derived.

The remaining time for these data is

$$
 \int_0^{1/4}
 \frac{dx}{\sqrt{17/64-x^2+(m_4+9c/4)x^4+c^2 x^8}} .
$$

The denominator decreases on this interval for every recorded row. The verifier checks this derivative sign, then bounds the integral with left and right rectangles on 4,096 cells. It uses integer square roots and rounds outwards on the recorded decimals. All intervals lie inside **0.50045 to 0.50047**. Thus a 0.45 sequence fits this continuation. An ideal conformal-gap readout is an apparatus assumption. Measurements at different delays are on separately prepared copies. The order-$\lambda^2$ transition probability calculation takes the limit of weak probing on the unperturbed background.

## Funding the switch

Here is a concrete energy reservoir for this continuation. Give a homogeneous classical clock coordinate $\theta$ a conjugate momentum $p$ with conformal energy $|p|$. Write $\mathcal H(g)=K+h(g)$ for the uncalibrated quantum Hamiltonian after the drive, and $G_0$ for its ground energy before release. At coupling $g_0>0$ choose the combined Hamiltonian

$$
 B=|p|+\langle\mathcal H(g(\theta))\rangle-G_0 g(\theta)/g_0 .
$$

Take $g=g_0$ at $\theta=0$, $g=g_0\cos^2(\pi\theta/(2T))$ until $T$ and zero thereafter. The offset is one interpolation of the two endpoint conventions. It affects clock momentum but only the overall phase of the state. With zero coupling take the offset identically zero. The incident trace's remaining wall energy is reassigned to the clock at initialization. The matched control starts with the same total $B$ and puts the missing excitation in the clock.

While $p>0$, Hamilton's equations give $\theta'=1$ and $p'=-\langle\partial_\theta \mathcal H\rangle+(G_0/g_0)g'$. Thus the recorded calibrated work **W** is exactly the decrease in clock momentum at the end. No free external work is required *in this auxiliary model*, but the clock has to be supplied. Because the combined conformal Hamiltonian has no explicit $R$, the total proper energy per solid angle is $\xi B/R$. Its derivative gives the assumed radiation pressure. This is an effective homogeneous degree of freedom, without a proposed local microscopic implementation.

### The clock cannot stall for these inputs

Let $D=\sum_{n=1}^M n^2$, $a=D g_0/2$, and $E=\langle\mathcal H(g)\rangle$. During monotone removal,

$$
 \frac{dE}{d\eta}=g g'\sum_n\left\langle
 Y^2\left(\sum_i q_{ni}^2-\frac{n^2}{2\omega_n}\right)
 \right\rangle
 \ \le\ \frac{D}{2}|g'|\,\langle|Y|\rangle .
$$

The first term is nonpositive. The second uses $g|Y|\le\omega_n$. On the pump grid $|Y|\le L$ and every projected field radius squared is positive semidefinite. Therefore $E\le H+G_0+aL$ for either preparation, where $H$ is the larger initial calibrated excitation. The box bound is below $B$ in every row. The interpolated offset is nonpositive in the budget, so $p$ cannot reach zero. The same inequality controls a sudden switch by integrating at fixed state over $g$. It is an exact bound for continuous-time evolution of each finite matrix at the specified initial energy. It does not certify the fidelity of the discretization.

For the canonical unboxed system, assume the same initial energies and second moments. Let $s=\sqrt{\langle Y^2\rangle}$, $u=\sqrt{1+2\sup E}$. Since $h(g)\ge0$ as a form, $|s'|\le\sqrt{\langle P^2\rangle}\le u$. Integrating the previous inequality using $\int_0^T t|g'|dt=g_0T/2$ gives

$$
 u\le z+\sqrt{z^2+1+2(E_{\rm initial}+a s_{\rm initial})},
 \qquad z=aT/2 .
$$

The table reports the resulting conditional upper limits for $T=0.15$ and $0.40$. No error bound transferring the measured moments to an unboxed field theory is assumed. The available wall energy and the work of releasing the field are separate quantities. A large reserve does not turn that work into energy supplied by the original wave.
