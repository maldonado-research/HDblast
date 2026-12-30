# Charging and discharging a conformal reservoir on the shell

[Exact examples](identities.py) · [Wall equations](../HDBLAST_SURFACE_FIELD_20261228/action.md) · [Quantum Hamiltonian](../HDBLAST_PAIR_20261229/model.md) · [Earlier ideal clock](../HDBLAST_PROBE_20261229/clock.md) · [Peak work bounds](../HDBLAST_ACTIVE_20261230/budget.md)

A pulse can start a homogeneous degree of freedom from rest in this effective model. Retained energy depends on **when the coupling closes**. A permanent coupling returns all of the borrowed energy when the trace vanishes. The pulse, the mechanism that stores its energy and the later work done by that mechanism are distinct ingredients.

## Stress and charge

Use AdS units and per-unit-solid-angle normalization. Dots are proper time derivatives and primes are conformal time derivatives, $d\tau=R\,d\eta$. The induced metric is $h=R^2(-d\eta^2+d\Omega_3^2)$. Put $X_\chi=-h^{ab}\partial_a\chi\,\partial_b\chi/2$. The kinetic Lagrangian density $P(X)=\kappa X^2$ has

$$
 T_{ab}=P_X\partial_a\chi\,\partial_b\chi+P h_{ab},\qquad
 \rho=2X P_X-P=3P,\qquad
 c_s^2=\frac{P_X}{P_X+2XP_{XX}}=\frac13 .
$$

The last equality describes the principal part of the uncoupled kinetic sector for $X>0$, $\kappa>0$. Both kinetic coefficients are positive there. In four world-volume dimensions this choice is Weyl invariant for weight-zero $\chi$. The vanishing trace equation $XP_X=2P$ fixes this power for a differentiable function of $X$ alone on $X>0$.

A single scalar with a coupling depending directly on its value loses continuous shift symmetry. To preserve a common shift, take two scalars with kinetic densities $8\kappa X_+^2$ and $8\kappa X_-^2$. Use only the difference $s=\chi_+-\chi_-$ in the interactions. The common momentum is conserved. In its zero sector $\chi_\pm'=\pm s'/2$. Each field has positive kinetic energy when moving. Dropping the common constant and dividing out the gravitational weight $\xi=10^{-4}$ gives

$$
 u=s',\qquad L_{\rm kin}=\kappa u^4/4,\qquad
 p=\kappa u^3,\qquad D=3\kappa u^4/4,\qquad
 \rho_s=\xi D/R^4,\quad p_s=\rho_s/3 .
$$

Here $p$ is the kinetic momentum of the relative coordinate. The individual kinetic momenta are $+p,-p$. The relative shift is broken by design. At $u=0$ the kinetic principal symbol degenerates. The homogeneous equations below specify how to start from rest on the initial plateau. They give no well-posedness or stability result for spatial perturbations at zero, or for a branch that stalls during release.

## An interaction that supplies its own reaction force

Let $I=|\Phi|^2/\Phi_*^2$ with $\Phi_*>0$, $F=I^3$ and $w(s)$ a nonnegative gate. For the runs use $\Phi_*=0.0055$ and the quintic gate

$$
 x=\min(1,\max(0,(s-s_1)/\delta)),\qquad
 w=1-10x^3+15x^4-6x^5=(1-x)^3(1+3x+6x^2).
$$

Write $D_*=3\kappa/4$ for the kinetic scale at unit speed. The default receiver starts with $s=u=0$. Nonzero initial speeds are separate sensitivity tests. Add a term linear in the velocity to the conformal Lagrangian,

$$
 L_{\rm load}=-\xi\kappa w(s)F(\Phi)s' .
$$

This is a model assumption. On the round wall it amounts to integrating $-\xi\kappa w F\,ds\wedge B$ with the comoving volume form $B=d\Omega_3$ of the **unit** sphere, oriented with time first. A fixed comoving form adds reference structure. Equivalently $B$ can be the pullback of the volume form by three material coordinates valued in a unit three-sphere. Varying that map on a region with fixed boundary gives terms proportional to $d(w F\,ds)\wedge\iota_{\delta} B$, where the contraction denotes the pulled-back contraction on the target. They vanish on the identity map for spatially homogeneous $F$ and $s$. In general they impose extra equations. This construction describes the round sector and supplies no independent dynamics for an inhomogeneous material medium.

The form has no metric variation at fixed map and adds zero to the Legendre energy. It changes both equations of motion. During loading, with release and any other $s$-dependent operations inactive, set $\Pi=p-\kappa wF$ and $a=\Pi/\kappa$. Variation gives

$$
 p'=\kappa w F',\qquad a'=-w_s u F,\qquad
 u=\sqrt[3]{a+wF},\qquad
 D'=u p'=\kappa w u F' .
$$

The sign in $a'$ follows from the explicit derivative of the Lagrangian at fixed velocity. The shift charge still vanishes because the two canonical momenta shift oppositely. With $Z$ the trace coefficient summed over both sides, $v=\dot\Phi$, the added **proper** acceleration is

$$
 \Delta\dot v=-\frac{\xi\kappa w u}{2 Z R^4}\nabla_\Phi F,
 \qquad \nabla_\Phi F=6 I^2\Phi/\Phi_*^2 .
$$

In conformal time the trace momentum is $2ZR^2\Phi'$. Its derivative contributes $2ZR^4(\dot v+3kv)$ with $k=\dot R/R$, fixing the factor of $R^4$. The force is central in each real pair, preserving its rotation charge apart from the inherited bulk flux. The trace density source $2Z v\cdot\Delta\dot v=-\xi\dot D/R^4$ cancels the reservoir source $\dot\rho_s+4k\rho_s$. Equivalently,

$$
 D_f-D_i=\int \kappa w u\,dF,\qquad
 \Delta(\xi D/R)=\int\frac{\xi\kappa w u}{R}\,dF-
                     \int\frac{\xi D}{R^2}\,dR .
$$

Both signs of $dF$ matter. The second term in the proper ledger is the expansion work. Add $\rho_s,p_s$ to the original junction **from the initial radius**. Keep the bulk flux and normal pressure evaluated with the changed trace. No new normal flux is introduced by the tangential interaction.

## How much can remain?

Start at $F_i=0$, $u_i\ge0$. On the opening plateau $u^3=u_i^3+I^3$. For $u_i=0$ this gives the regular homogeneous prescription $u=I$, $D=3\kappa I^4/4$. The load force then reduces to the gradient of this conformal potential with the same trace normalization. A stationary trace at zero cannot launch this clock. If $w=1$ throughout a pulse and $F_f=0$, then $D_f=D_i$ exactly.

With $w_s\le0$ and $u\ge0$, $a$ cannot decrease. At a completed crossing of the gate,

$$
 u_f^3=u_i^3+\int I^3(-dw),\qquad
 D_f=\frac{3\kappa}{4}\left(u_i^3+\int I^3(-dw)\right)^{4/3}.
$$

The measure $-dw=30x^2(1-x)^2dx$ has mass one on the closing interval. For a start from rest $u_f$ lies between the minimum and maximum $I$ sampled there. A strictly positive overlap gives positive terminal energy. A gate that is never reached supplies no such guarantee. This identity is exact for the **reacting** trace. It also bounds intermediate $u^3$ by $u_i^3+\max I^3$ since the integral and instantaneous weights sum to one. It does not license extrapolating the unperturbed trace to large $\kappa$.

For example the test profiles $I(x)=1+x$ and $I(x)=1-x$ give $\int I^3(-dw)=99/28$ and $5/28$ respectively. These elementary examples use a prescribed profile on the gate. They are checks on the integration and have no associated incident wave data. Run **python3 -IB identities.py** for rational checks on these values, signed power and the expansion bound below.

If a release requires a certified reserve $D_{\rm req}$, an equivalent condition on any completed loading trajectory is

$$
 u_i^3+\int I^3(-dw) \ge \left(\frac{4D_{\rm req}}{3\kappa}\right)^{3/4}.
$$

A nonzero seed contributes $\xi D_i/16$ to the density at radius two. On the otherwise empty initial receiver with $m_2=8$, $k_2^2=(9/8+\xi D_i/16)^2-1-1/4+8/16$. A seed alters its own loading history. Holding the trajectory fixed while inferring a seed gives only a conditional estimate.

## Release at a variable speed

After the loading gate has closed and the trace drive is absent, write $E=\langle H_0(g)\rangle$ for the uncalibrated quantum energy and $G$ for the initial joint ground energy at $g_0=10$. Let $g$ stay at $g_0$ up to $s=s_*$ and then follow $g_0(1-z)^3(1+3z+6z^2)$ with $z=(s-s_*)/\ell$ over a stroke of length $\ell$, remaining zero beyond. The calibration $-Gg/g_0$ is part of the reservoir potential. Changing it changes the force even though at prescribed $s$ it contributes only a quantum phase.

$$
 p'=-g_s\left(\langle\partial_g H_0\rangle-G/g_0\right),\qquad
 D+E-Gg/g_0=D_0+H_i,\quad H_i=E_i-G.
$$

Here $D_0$ is the reserve at the start of the stroke. Before it, a free interval from $s_a$ to $s_*\ge s_a$ takes $(s_*-s_a)/u_0$ and evolves the quantum state with $H_0(g_0)$. In particular the relative phase at release is a physical input. If the drive includes a shutdown factor $f(s)A$, add $-f_s\langle A\rangle$ to $p'$ during shutdown and $f\langle A\rangle$ to the energy. That force vanishes for a shutdown wholly inside a verified subthreshold interval.

Define calibrated withdrawal $W=E-Gg/g_0-H_i$. Until a first stall,

$$
 u= u_0 (1-W/D_0)^{1/4},\qquad
 u_0=(4D_0/(3\kappa))^{1/4},\qquad
 \Delta\eta_{\rm stroke}=\int_{s_*}^{s_*+\ell}
 \frac{ds}{u_0(1-W/D_0)^{1/4}} .
$$

If a monotone-release peak bound gives $E\le C$ then $W\le U=C-H_i$ for $G\ge0$. A strict $D_0>U$ precludes reaching zero speed by continuity. At fixed $\kappa$ a sufficient condition to complete the **stroke alone** within $t$ is $D_0> U+(3\kappa/4)(\ell/t)^4$. The pre-stroke wait and subsequent experiments require their own time. A constant unit speed at varying preload would change $\kappa$ across runs. At fixed $\kappa$, maintaining unit speed throughout an actual release requires $W=0$ throughout. The stroke spends conformal reserve. The proper energy of the whole surface includes the trace and expansion work as well.

## Time available with the bulk retained

The isolated reservoir and quantum sector after shutdown have combined density $\rho_r=\xi(D_0+H_i)/R^4$ and pressure $\rho_r/3$, also during the stroke. Assume $\rho_r\ge0$. The classical trace and waves can remain active. Suppose the regular expanding solution continues with mass $m\ge0$, $w=0$, the trace drive permanently absent, and no new surface constituents. Write $T=9/8$, total matter above tension $(\rho,p_{\rm wall})$, angular gradient $J=\sum_j\lambda_j|\Phi_j|^2/R^2$ and $\Lambda=\max\lambda_j=63$. The junction yields

$$
 \begin{aligned}
 \mathcal E &= k^2-17/64+R^{-2}=m/R^4+2T\rho+\rho^2,\\
 \frac{d\mathcal E}{d\ln R}
 &= -4m/R^4-6(T+\rho)(\rho+p_{\rm wall})-4P_\perp
 \le 2(1-2TZ)J .
 \end{aligned}
$$

Indeed $P_\perp\ge-J/2$, $\rho+p_{\rm wall}\ge2ZJ/3$ and
$J\le\Lambda\rho/[Z(\mu^2 R^2+\Lambda)]$ by the trace mass term. Since $\rho\le\mathcal E/(2T)$, $Z=0.05$, $\mu=8$ and $1-2TZ>0$, integration from any qualifying $R_a>8/\sqrt{17}$ gives

$$
 0\le\mathcal E(R)\le\mathcal E_a
 \left(\frac{1+\Lambda/(\mu^2R_a^2)}{1+\Lambda/(\mu^2R^2)}\right)^{71/9}
 \le\mathcal E_{\max}=\mathcal E_a(1+\Lambda/(\mu^2 R_a^2))^{71/9}.
$$

With $x=1/R$ and $dx/d\eta=-k$, the interval to infinite radius obeys

$$
 \arcsin\frac{1/R_a}{\sqrt{17/64+\mathcal E_{\max}}}
 \le \Delta\eta \le
 \arcsin\frac{1/R_a}{\sqrt{17/64}} .
$$

For example $R_a=4$ and $\mathcal E_a\le0.027$ give $0.465<\Delta\eta<0.51$. For the lower estimate replace the exponent by eight, bound the arcsine argument below by $0.449$ and use $y+y^3/6+3y^5/40$. This is a conditional bound on the expansion clock. It cannot establish continuation past an emitter endpoint, continued absence of the drive if no permanent shutdown exists, or the absence of a singularity. In the separate vacuum comparison, replacing the **entire** remaining matter by radiation with $c=R_a^4\rho_a$ and fixing $m=m_a$ gives the more specific integral

$$
 \int_0^{1/R_a}\frac{dx}{\sqrt{17/64-x^2+(m_a+9c/4)x^4+c^2x^8}} .
$$

That replacement requires a new matching assumption for the residual trace and bulk.

## A separate impulsive comparison

A one-time conversion can preserve energy and rotation charge at fixed $R$. In each real pair project $v_j$ onto $\Phi_j$ to obtain $v_{j,\parallel}$, taking the whole velocity if the trace is zero. Replace $v_j$ by $v_j-(1-r)v_{j,\parallel}$ with $0\le r\le1$. This preserves every determinant $\Phi_j\times v_j$. Add
$\Delta D=ZR^4(1-r^2)\sum_j|v_{j,\parallel}|^2/\xi$ to the reservoir and set the new kinetic momenta to $\pm\kappa[4(D+\Delta D)/(3\kappa)]^{3/4}$ with both gates inactive. Total density and the spatial junction match. Pressure and the returned characteristic generally change. This map needs an independent preparation or transfer law. It is a comparison to the continuous mechanism and supplies no derivation of it.

Throughout, the stored energy is coherent. A radiation equation of state by itself gives no entropy, particle distribution or evidence of a hot plasma.
