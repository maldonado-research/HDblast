# Can the expanding wall pay for a smooth interaction?

[Study](README.md) · [Clock table](funding.csv) · [Calculation](funding.py) · [Original junction and release](../HDBLAST_PROBE_20261229/clock.md)

**In the auxiliary radiation-wall model the clock has enough reserve for every unmeasured three-level pulse tested.** We bound the highest energy it can be asked to supply at any time. A small net work at the end would be insufficient to show this. The bound avoids an occupation cutoff. It assumes the recorded launch moments and a regular unitary evolution.

## Where the time and energy come from

Retain the prior conditional comparison at shell radius 4. The remaining bulk waves are replaced by equal Schwarzschild–AdS interiors, with the recorded mass $m$, no matter flux, no escaping energy or radial momentum and no extra normal matter force. The total wall density above tension is $\rho=\xi B/R^4$, $\xi=10^{-4}$, with conformal budget $B=256\rho_4/\xi$. In this model the combined conformal Hamiltonian is independent of radius. The proper energy per solid angle $\xi B/R$ does work at pressure $\rho/3$. With tension $9/8$, $x=1/R$, $d\eta=d\tau/R$ and $k=\dot R/R$,

$$
 dx/d\eta=-k,\qquad k^2=(9/8+\rho)^2-1-x^2+mx^4,\qquad
 \dot k=x^2-2mx^4-4(9/8+\rho)\rho .
$$

The last relation follows by differentiation with $\dot\rho=-4k\rho$. Backreaction of the total energy is retained in this junction. The [recorded integral](../HDBLAST_PROBE_20261229/clock.csv) gives between 0.50045 and 0.50047 conformal time remaining. The first switch uses 0.15. Both immediate pulses fit. For delays require $d+T<0.35045$ to ensure completion here. The wider range through 0.36 in the tables covers the earlier necessary time bound for any continuing branch with nonnegative mass and density. Affordability only applies to the specified radiation wall.

Continue the homogeneous classical clock of the release study. With momentum $p_c>0$ its coordinate advances at unit speed and the budget is $B=|p_c|+K_{\rm pump}+E$. The disconnected pump energy $K_{\rm pump}$ is constant and $E=\langle H_0+\kappa W\rangle$ is the field energy. The coupling depends on the clock coordinate. Thus $p_c'=-\kappa'\langle W\rangle=-E'$. The recorded credit after release is $B-K_{\rm pump}-E_0$, where $E_0$ is initial mean free energy. This is a mean-field clock. It covers neither shot-by-shot work fluctuations nor an initial joint measurement. The wall and clock are an assumed replacement for the original source. The switch has no derived microscopic implementation.

## A bound from the unperturbed state

Use the [smooth profile](smooth.md). For three levels the free vacuum variance at a point is 3, so $W=\int[(\phi^2-9)^2-54]\,d\mu\ge-54$ in normalized angular measure. The falling half can add at most $54\kappa_{\max}$. The rising half needs an upper bound.

Use the joint pure state including its spectator as a purification. Let $\psi_f$ be the freely evolving state from onset, $L=\|H_0\psi_f\|$, $U\ge\sup\|W\psi_f\|$ during the rise and $w\ge\langle W\rangle$ at onset. Assume the energy identity, continuity at onset and Duhamel's formula on these states, with finite indicated moments. Put $A(t)=\int_0^t\kappa$ and $\Delta=\psi-\psi_f$. Then

$$
 \|\Delta\|\le U A,\qquad
 E_0-\langle H_0\rangle_\psi
 =-2\mathrm{Re}\langle H_0\psi_f,\Delta\rangle-\langle\Delta,H_0\Delta\rangle
 \le\min(E_0,2LUA).
$$

The useful cancellation during the rise is

$$
 \frac{d}{dt}\frac{E-E_0}{\kappa}
 =\frac{\kappa'}{\kappa^2}(E_0-\langle H_0\rangle_\psi).
$$

At onset the ratio tends to the initial expectation of $W$ by the energy identity. Use $2LUA$ until $t=aT$ and $E_0$ afterwards, with any $0<a\le1/2$. Since $\int_0^t\kappa' A/\kappa^2=t-A(t)/\kappa(t)$, the early term has no singularity. Set $G(a)=35a^4-84a^5+70a^6-20a^7$. A uniform bound over the entire pulse is

$$
 E-E_0 \le \kappa_{\max}\left[54+\max(w,0)
 +2LUT\left(a-\frac{G(a)}{g(a)}\right)\right]
 +E_0\left(\frac{g(1/2)}{g(a)}-1\right).
$$

All terms entering the upper estimate on the rise are nonnegative. Minimizing the right side over 500 split points only improves the estimate. No optimality is required. The same inequality follows for bounded potential truncations $\min(W,J)$ with $J>0$ and uniform free moment bounds. Existence of the propagator in a continuum field theory is a separate problem.

## Independent evaluation

[receive.py](receive.py) applies the tridiagonal free number operators once with one extra radial site to give [the second energy moment](free.csv). To compute $U^2$ use the exact angular average of two quartic vertices at points $u,v$. For each radial level $n$ of dimension $D=n^2$, the angular directions in oscillator space are uniform conditional on its squared radius. Pair the factors at the two points in all ways. Each same-point pair contributes $D$ and each cross pair contributes $n\chi_n(u\cdot v)$, using the character convention of the [tower calculation](uv.md). Divide by $D(D+2)\cdots(D+2j-2)$ for $2j$ factors and multiply by the radius to power $2j$. The product of up to four cross characters averages to its singlet multiplicity, padding with $\chi_1=1$. The result is a polynomial in the three squared radii. Coincident points give a separate Jensen upper check.

Use the [free quadrature Fourier table](kick_moments.csv) to bound $\langle W\rangle$ on $[0,0.36-T]$ and $\langle W^2\rangle$ on $[0,0.36-T/2]$, with 512 interpolation intervals and the [second derivative allowance](smooth.md). The [radial matrix check](radial.py) tests the polynomial against an independent operator construction. The maximum calculated draw bound is 103.893 rounded up. The minimum margin exceeds 477 across all 72 rows. The large surplus makes the energy budget a weak discriminator at three levels. Adding more modes changes the vacuum subtraction and the cost of the switch. These numbers cannot be carried over to the infinite tower.
