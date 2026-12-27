# A common turn-on sends too much energy into the guide

[Study](../README.md) · [Rational checks](check.py) · [Impulse and duration](window.md) · [Earlier thermal filter](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md)

**Start the filter and guide empty. Multiply every thermal input by the same envelope. Even after charging the field that returns from the guide, more than 1.79 times the requested energy is already beyond a nearby section at the end of the first test window.** This comparison counts net energy that has crossed the section. It also counts the part still stored in the field beyond that section.

This is a test of a specific turn-on rule and time alignment. It says little about the total energy of a much longer pulse. The benchmark itself can be extremely small near turn-on. A delay allowance, a different envelope for each degree, a prepared field or a varying filter would change the problem.

## Inputs and target

Freeze the [source parameters](../../HDBLAST_RETURN_PATHS_20261227/selective/README.md) at age 0.10001. Time $t$ now measures elapsed time from an independent cold start of the scattering system at those parameters. The source heat bath is already hot. Use light speed and anti-de Sitter length one, surface radius $e=1.8$, temperature $\Theta\ge1350000$ and reference power per area $0<J\le0.196$. This is a fixed-coefficient experiment in a straight guide with a three-sphere of constant radius. The exterior has no incoming signal from infinity.

For harmonic index $2\le n\le N=1300000$ use all $n^2$ copies. Block the other indices. At each copy the incident amplitude $x(t)$ is a stationary thermal field multiplied by the common deterministic envelope $h(t)$, with $h(t)=0$ before zero and $|h|\le1$. Use the original [thermal power measure](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md), with no adjustment for group speed. Count excess over vacuum or the corresponding classical random amplitudes. The target for elapsed duration $T$ is
$$
 E_*(T)=J\int_0^T |h(t)|^2\,dt>0.
$$
This tests exact tracking from the beginning, including any oscillations in the imposed envelope. The envelope need not be monotone.

Write $r=Q^{1/3}$ for the filter width parameter. Keep the reciprocal two-port fixed, with $0.687\le\beta\le1$ and $r\ge0.0375$, encompassing $Q\ge1.06 f$ at the reference age. These are explicit conditions. A new stationary fit after coupling the load must be checked against them. The transfer from hot input to the guide port before external feedback is
$$
 H(s)=\frac{\sqrt{\beta}\,(s/\omega_c)^{12}}{\prod_{j=0}^{11}(s/\omega_c-p_j)},\qquad
 p_j=-\sin\alpha_j+i\cos\alpha_j,\quad \alpha_j=(j+1/2)\pi/12,\quad
 \mu=\frac{\sqrt{n^2-1}}{e},\quad \omega_c=\frac{\mu}{r}.
$$
Here $s$ denotes Laplace frequency. Only causality, initial rest and the contraction property of the exterior reflection channel $S_{22}$ will be used in addition to this transfer. The estimate applies in either orientation of the reciprocal device.

## Energy balance with a passive load

Each initially empty scalar mode obeys $\psi_{tt}-\psi_{zz}+\mu^2\psi=0$ on $z>0$. Use velocity $v=\psi_t$, outward traction $F=-\psi_z$, and energy-normalized right and left waves $b=(v+F)/2$, $a=(v-F)/2$. Then $\operatorname{Re}(v^*F)=|b|^2-|a|^2$. At zero the boundary equations are
$$
 b_0=Hx+S_{22}a_0,\qquad a_0=\Gamma b_0,\qquad
 \Gamma=\frac{s-\kappa}{s+\kappa},\qquad \kappa=\sqrt{s^2+\mu^2},\quad \operatorname{Re}\kappa>0 .
$$
Indeed the outgoing solution decays as $\exp(-z\kappa)$ in the Laplace domain and $F=(\kappa/s)v$. The returning component is determined by the load. There is no independent velocity actuator. The temporal filter obeys the [lossless energy identity](../../HDBLAST_THERMAL_ROUTING_20261227/beam.md). For a single mode, with $c$ the outgoing wave to the hot side and $B_{\rm filter}(T)$ the stored energy,
$$
 \|x\|^2-\|c\|^2=B_{\rm filter}(T)+\|b_0\|^2-\|a_0\|^2,\qquad B_{\rm filter}(T)\ge0 .
$$
Here norms are on $[0,T]$. If the unused output is returned locally, the hot side must supply the outward energy **plus** the filter inventory. Energy in the apparatus that imposes the envelope is outside this balance.

At a section $z=L$ take norms on $[L,L+T]$. The net energy is $\|b_L\|^2-\|a_L\|^2$, equal by conservation to
$$
 \int_L^\infty \tfrac12(|\psi_t|^2+|\psi_z|^2+\mu^2|\psi|^2)(L+T,z)\,dz .
$$
The initial field was zero and the first arrival is at time $L$. Orthogonality gives the sphere-integrated energy by adding copies. Denote the sum of expected net energies by $E_L(T)$ in the same area normalization as $J$. No assumption of pointwise positivity of power is needed. Finite-distance energy does not establish permanent escape or deposition at a receiver.

## Control of reflection and propagation at the front

Write $G$ for causal convolution with transform $\kappa-s$. Its kernel is
$$
 g(t)=\frac{2}{\pi}\int_0^\mu\sqrt{\mu^2-\xi^2}\cos(\xi t)\,d\xi,\quad t\ge0 .
$$
For real $s>0$ integrate $s/(s^2+\xi^2)$ with the indicated weight by $\xi=\mu\sin\theta$ and then $\tan\theta$. The result extends analytically to the right half-plane. Hence $|g(t)|\le\mu^2/2$. Let $V$ integrate from the start of the time window. The impedance is $I+VG$, with $\|VG\|\le\delta=\mu^2T^2/4$ by integrating the absolute kernel bound. Thus
$$
 \Gamma=-(2I+VG)^{-1}VG,\qquad \|\Gamma\|\le\gamma=\delta/(2-\delta) .
$$
In the windows considered $\delta<1$. The feedback equation has a unique causal solution by contraction since $\|S_{22}\|\le1$. In particular,
$$
 \|Hx\|\le(1+\gamma)\|b_0\|.
$$

Propagation of $b$ after removing the light travel time is $\exp(-LG)$, since each wave transforms by $\exp(-L\kappa)$. One can restrict the convolution exponential term by term to the time window by causality. The inverse on that finite interval has norm at most $\exp(L\mu^2T/2)$. Consequently
$$
 \|b_L\|^2-\|a_L\|^2
 \ge \frac{1-\gamma^2}{(1+\gamma)^2}e^{-L\mu^2T}\|Hx\|^2
 \ge (1-\delta)(1-L\mu^2T)\|Hx\|^2 .
$$
Both factors in the last expression are positive for the distances and durations below.

## A lower bound for every common envelope

For $y=Hx$ use the exact finite-time inverse $\sqrt\beta\,x=(I+K)y$, where
$$
 \prod_j(1-p_j w)=\sum_{k=0}^{12} b_k w^k,\qquad
 K=\sum_{k=1}^{12}b_k\omega_c^k V^k.
$$
These constants $b_k$ are polynomial coefficients. They are positive by pairing conjugate poles. No stable infinite-time inverse is required. Integrating the square of the regular kernel over the triangle $0<t'<t<T$ gives the Hilbert–Schmidt norm squared
$$
 D(u)=\|K\|_{\rm HS}^2=
 \sum_{j,k=1}^{12}\frac{b_j b_k u^{j+k}}{(j-1)!(k-1)!(j+k-1)(j+k)},\qquad u=\omega_c T .
$$
The kernels of $K$ and $K^\dagger$ have disjoint support up to a null set. Expanding $(I+K)^\dagger(I+K)$ therefore gives
$$
 \|I+K\|^2\le 1+\sqrt{2D(u)}+D(u)=A(u),\qquad
 \|Hx\|^2\ge \beta\|x\|^2/A(u).
$$
This last inequality holds for each realization. Its ensemble average needs only the incident mean power at each copy.

Partition the indices into 200 consecutive blocks of 6500, omitting index one. For a block ending at $m$ let $C_m$ count copies by summing $n^2$, and put $y_m=m/(e\Theta_0)$, $\Theta_0=1350000$. Before gating, that block has incident power divided by $J$ above
$$
 W_m=\frac{3 C_m\,800(1.35)^5}{0.196(24.89)(e\Theta_0)^3}
 \left(1.644-y_m+\frac{y_m^2}4-\frac{y_m^3}{36}\right).
$$
Indeed the prefactor in the thermal measure grows as $\Theta^2$, the threshold in scaled frequency is at most $y_m$, and the full integral of $x/(\exp x-1)$ is $\pi^2/6$. To bound the omitted integral use $x/(\exp x-1)\le1-x/2+x^2/12$. Multiplying by $\exp x-1$ and subtracting $x$ leaves only nonnegative Taylor coefficients, starting at degree five. The normalization $24\zeta(5)<24.89$ follows from the integral test.

Replacing $\mu$ by $\mu_m=m/e$ gives the bound
$$
 \frac{E_L(T)}{E_*(T)}>
 \sum_m W_m\frac{\beta(1-\mu_m^2T^2/4)(1-L\mu_m^2T)}
 {A(\mu_m T/r)} .
$$
The common factor $\int|h|^2$ cancels. The right side decreases with duration and distance and increases with $\beta$ and $r$. In particular the stated lower bounds also apply at shorter durations with nonzero target.

| Minimum $\beta$ | Minimum $r$ | $T$ in units of $10^{-9}$ | Ratio above at $L=0$ | Ratio above at $L=2\times10^{-6}$ |
|---:|---:|---:|---:|---:|
| 0.687 | 0.0375 | 50 | 1.81 | 1.79 |
| 0.687 | 0.0375 | 62 | 1.03 | 1.01 |
| 0.80 | 0.039 | 50 | 2.33 | 2.30 |
| 0.80 | 0.039 | 67.9 | 1.04 | 1.03 |

The second parameter range includes the earlier [capped reciprocal example](../../HDBLAST_THERMAL_ROUTING_20261227/checks.md). Its unloaded stationary fit does not imply that the same settings match stationary power after feedback. The early exclusion only needs the stated input and filter inequalities. The [independent impulse test](window.md) also limits arbitrary rescalings of the total energy at fixed cutoff.

Run **python3 -IB check.py**. The standard-library checker uses rational coefficients, upper Taylor bounds on the six sines, square roots rounded upwards and block contributions rounded down. The two tests use the same frozen geometry. Neither accounts for the time dependence of the gravitating shell, changes in the thermal bath or an actual detector response.
