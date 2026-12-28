# Two thermal windows with a decreasing work store

[Study](README.md) · [Exact checks](kinetic.py) · [Earlier scalar test](../HDBLAST_FIRST_RECOIL_20261227/force.md) · [Thermal mode count](../HDBLAST_THERMAL_BANDS_20261226/modes.md)

**Changing the beam shape lets a particle source meet the power, pressure and local entropy tests through age 0.8 without ever replenishing its work store.** The angular and frequency windows stay fixed. A gradual shift in power toward the more radial window lets the shell keep over 0.000083 in work density, compared with the required 0.000005. The starting store supplies energy to the heat bath. The construction still requires an ideal variable transmission law.

The result concerns the emitting boundary. We use the exact discrete spherical channel count of the earlier model with continuous frequency, and assign the emitted flux the stress of outward massless particles. That assignment is a high-frequency approximation for waves. We assume an empty incident exterior, isotropic tangential orientations, independent thermal inputs in local equilibrium, instantaneous selection, negligible hardware stress and no radiation stored in the device. We do not prescribe the prior normal force or the later steering maneuver.

## Choose a direction distribution

Use emitter proper age $t$ in units of the anti-de Sitter light crossing time. Write $q=\sin^3\theta$ for angle to the outward normal. Take adjacent windows of width $L=0.001$ starting at $q_1=0.000064$ and $q_2=0.001064$. Within window $i$ set $y=(q-q_i)/L$ and
$$
 H(z)=3r^2-2r^3,\qquad r=\max(0,\min(1,z)),\qquad
 W_i(q)=\frac{H(25y)H(25(1-y))}{0.96 L}.
$$
Each window has unit integral and vanishing value and slope at both edges. Emit power per unit area and per $dq$ equal to
$$
 F=J[a W_1+(1-a)W_2],\qquad a=0.5+0.4t .
$$
The means $d_i=\int W_i(1-\sqrt{1-q^{2/3}})\,dq$ are approximately 0.00331316 and 0.00673604. With $d=a d_1+(1-a)d_2$, the normal pressure is $P=J(1-d)$. The bounds
$$
 0.0039<d<0.0051,\qquad 0.00136<-d'<0.00138
$$
follow by bounding the increasing deficit at the two ends of each of 1000 cells per window and integrating the polynomial weight exactly.

## Work, pressure and cooling

Keep the [fixed-radius shell and launch](../HDBLAST_RETURN_PATHS_20261227/launch.md). Set $e=1.8$, $A=\sqrt{1+e^2}$, $g=3A/e-e/A$, $w=\sin^2(5\pi t)$ up to 0.1 and $w=1$ thereafter. Use
$$
 \Sigma_i=(A-\sqrt{A^2-8/e^2})/(2e),\quad
 \Sigma=\frac g{8+(g/\Sigma_i-8)\exp(g\int_0^t w\,ds)},\quad
 J_0=\Sigma(g-8\Sigma),\quad J=wJ_0=-\Sigma'.
$$
With $b=A-2e\Sigma$ the junction gives
$$
 M=\frac{eJ_0}{6b},\quad V=M(1-w+wd),\quad U=\Sigma-V,\quad p_e=\Sigma-2V.
$$
The useful identity is
$$
 V'/M=wZ(1-w+wd)-w'(1-d)+wd',\qquad
 Z=16\Sigma-g-2eJ_0/b.
$$
Here $0.064<\Sigma<0.20233$, $1.33<b<1.831$, $0.13<J_0<0.205$ and $-3.2<Z<0.166$. For the last upper bound, $Z$ increases with $\Sigma$ since $16>2eg/b+4e^2 J_0/b^2$, and one can evaluate it at 0.20233. Now $w'\ge30w(1-w)$ and $0.166d<-d'$. The first inequality controls the $w(1-w)$ term and the second controls the $w^2d$ term. Thus **$V'<0$ for positive age**. This addresses the [earlier need to restore work](../HDBLAST_THERMAL_ROUTING_20261227/entropy/README.md) by changing the angular law.

Since $V\ge Md$, the work store exceeds 0.000083. With $0\le w'\le5\pi$ we have $2|V'|<1.76$ and $|p_e'|\le\max(J,2|V'|)<1.76$. During the ramp $\Sigma>0.192$ and $V\le M<0.047$. Later $V=Md$, so $U>0.0637$ throughout and $|p_e|\le\Sigma$. The temperature $\Theta=10^6\sqrt{U/0.10278215}$ exceeds 780000 even allowing the full cooling history. At the endpoints $V$ changes from about 0.04283427 to 0.00008507. Dissipating this difference into the bath together with $U'=-J-V'$ counts the energy once. The bath can warm during launch.

## Can the available modes supply the flux?

Let $\Theta_*=780000$, $D=e\Theta_*$, $h=1/(D q^{1/3})$ and $x_n=\sqrt{n^2-1}\,h=\omega_n/\Theta_*$. Open the spectral window
$$
 G(x)=H(10(x-0.9))H(10(7.1-x)).
$$
This selects angular frequencies between 702000 and 5538000, with unit response from 780000 to 5460000. Since $0.04\le q^{1/3}<0.128$, only $50000<n<1300000$ contribute. Every copy of a given harmonic receives the same treatment. At fixed $q$, the Jacobian is $|d\omega_n/dq|=\omega_n/(3q)$. With the earlier thermal normalization the available power per $dq$ is
$$
 S(q,\Theta)=\frac{800(\Theta_*/10^6)^5}{24\zeta(5)}
 h^3\sum_{n\ge2}\frac{n^2 x_n^2 G(x_n)}{\exp(x_n\Theta_*/\Theta)-1}.
$$
This is monotone in the actual temperature because all frequencies are fixed. The comparison temperature only sets a lower bound. Take the power transmission of each port to be $G(x_n)F/S(q,\Theta)$ on the windows and zero outside. It produces the required $F$ exactly in this kinetic model.

To check passivity at each port, $h<1/50000$ and the terms with $1+h\le z=nh\le7$ lie on the plateau. At $\Theta_*$ each such term including $h^3$ exceeds $h(1-h^2)z^4\exp(-z)$. The function $z^4\exp(-z)$ is unimodal with maximum below 24. On full grid cells the absolute quadrature error is bounded by $h$ times its total variation, at most $48h$. Allow another $72h$ for endpoint strips. The integral from 1 to 7 is $65\exp(-1)-4553\exp(-7)$. The resulting normalized sum before the prefactor exceeds 19.75. Since $24\zeta(5)\le25.125$, $S>181$ while $F\le0.205(0.82)/(0.96 L)<176$. The port transmission stays below 0.97 even using the unrounded bounds.

For one thermal input and exterior vacuum, the [local entropy removed](../HDBLAST_THERMAL_ROUTING_20261227/entropy/README.md) at power transmission $p$ is $s(m)-s((1-p)m)\ge p m\omega/\Theta$ by concavity of the bosonic entropy, where $m$ is the input occupation. Adding the bath entropy change $U'/\Theta$ gives a nonnegative balance at least $-V'/\Theta$. No return is credited with recoverable work. The changing filter and maintenance of thermal equilibrium are assumed free.

## What would falsify the wave interpretation?

An initially zero free scalar with the same angular cutoff **cannot** supply exactly these moments on every opening interval. The [surface inequality](../HDBLAST_FIRST_RECOIL_20261227/force.md) requires duration above $1.9\times10^{-7}$ to achieve even the lower deficit 0.0039 at positive integrated energy. The kinetic law would need an initial correction. No error estimate for later high-frequency propagation follows from this exclusion. The ideal spectral controls also supply no mechanism for resolving frequencies instantly. There is no flight-time or received-energy prediction here. The distinct directions have different delays and must propagate together in one geometry to test absorption at a moving wall.

Run **python3 -IB kinetic.py** for the rational checks. The code brackets square and cube roots on integer grids and exponentials by a positive Taylor sum and geometric tail. It prints a separate midpoint estimate for comparison.
