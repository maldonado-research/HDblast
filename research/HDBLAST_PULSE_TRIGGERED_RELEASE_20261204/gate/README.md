# How high a classical barrier can a late pulse cross?

The candidate adds a canonical scalar to a shell initialized at radius 120. Its false-vacuum energy replaces the parent's constant plateau, so that the initial total energy and pressure match the chosen endpoint. A classical pulse has to raise the field to the top of the barrier before energy from the lower vacuum becomes available. The bounds below show how shallow that barrier must be under the model assumptions. The subsequent release can be much larger than the energy initially supplied by the pulse. [Starting matter and geometry](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json)

Let $x=q/F$ where $q$ is the canonical displacement and $F>0$. In the proposed potential

$$
 U(x)=V+A[x^4/4-(1+b)x^3/3+bx^2/2],\qquad
 A=12V/(1-2b),\qquad 0<b<1/2 ,
$$

the false minimum is at $x=0$, the saddle along this degree of freedom at $b$, and the true minimum at 1. The height above the false state is

$$
 \Delta=U(b)-V=V\,b^3(2-b)/(1-2b).
$$

This height increases strictly with $b$. Until the first continuous crossing of $x=b$, $U\ge V$. A path can start by moving toward negative $x$ without affecting that conclusion. This is a classical, spatially uniform activation test. Quantum tunneling from a false state and localized bubble nucleation require different calculations.

## Constraint from the live gravitational mass

Write $N=\ln(a/a_0)$ and $H=\dot a/a>0$. Retain the parent model's Maxwell stress, Faraday equation, wall continuity and bulk mass balance. Its radial Maxwell amplitudes give $X=I+O$, $Z=I-O$, and signed flux $J=I^2-O^2$. The gravitational and magnetic combination $G=\mu/a^4+\rho(2+\rho)+B^2$ obeys

$$
 G'=-4\mu/a^4-6(1+\rho)(\rho+p)
       -2[1-(aH)^{-2}]B^2-2[X-B/(aH)]^2-2Z^2 .
$$

The wall observer measures non-tension density $\rho$ and pressure $p$. On a regular expanding solution with $\mu\ge0$ and nonnegative additional densities, the pre-crossing constraint gives $(aH)^2\ge a_0^2 V(2+V)-1>1$ at each archived start. Expansion thus persists up to the crossing as long as the regular branch continues. Scalar-potential pressure is allowed to be negative. The null energy condition $\rho+p\ge0$ suffices for $G$ to be nonincreasing. In the measured matter model the neutral dust $D$ also remains a spectator with $D'=-3D$ and $\rho+p\ge D$. Then

$$
 L=G-V(2+V)-2(1+V)D,\qquad L'\le0 .
$$

Indeed the positive derivative from subtracting the dust, $6(1+V)D$, is at most $6(1+\rho)(\rho+p)$. At the barrier $\rho\ge V+\Delta+D$. Substitution gives $L\ge 2(1+V)\Delta+\Delta^2$. One loses the extra dust subtraction if it can be converted to help launch the new field. The general condition follows from the same argument with $L=G-V(2+V)$. [Parent gravitational and Maxwell energy identity](../../HDBLAST_BULK_CAUSAL_REACH_20261204/flux/README.md)

| Starting state | Largest $\Delta/V$ allowed with spectator dust | Largest $b$ allowed with spectator dust | Largest $b$ under the enthalpy condition alone |
|---|---:|---:|---:|
| Fourfold center | $7.5874\times10^{-9}$ | 0.00155841 | 0.00217895 |
| Fourfold positive half-angle | $1.0624\times10^{-8}$ | 0.00174330 | 0.00228787 |
| Eightfold center | $7.5331\times10^{-9}$ | 0.00155469 | 0.00217706 |
| Eightfold positive half-angle | $1.0623\times10^{-8}$ | 0.00174324 | 0.00228784 |

The table gives necessary upper limits; being below a limit still requires a pulse and an interaction. The old dust, scalar kinetic energy and Maxwell sheet enter the initial inventory. No assumptions about the future sign of $J$ or the normal Maxwell pressure are required. Angularly inhomogeneous stress, extra bulk matter, negative bulk mass or a response before radius 120 can change the gate. The stronger postulated pressure bound $p+V\ge-(\rho-V)/3$ used in a different parent result need not hold while the potential climbs. [Full endpoint calculations](results.json)

## An incident-energy test for an interacting Maxwell sheet

Keep the inherited dust and scalar kinetic component as separate, freely diluting spectators. Let the electromagnetic sheet have nonnegative energy $S$ and pressure $S/3$, including when its positive coefficient depends on $q$. All newly generated massless radiation has density $R\ge0$ and pressure $R/3$. A topological coupling with zero metric stress contributes through energy exchange. Subtracting the spectators' continuity laws from the wall law gives the inclusive budget

$$
 \frac{d}{dt}(U+\dot q^2/2+S+R)
 =2(I^2-O^2)-3H\left[\dot q^2+4(S+R)/3\right].
$$

For $q=\dot q=R=0$ initially, the first saddle requires $2\int I^2dt\ge\max(0,\Delta-S_0)$. This factor of two is the model's two-sided junction normalization. Since $a\ge a_0$, the incident proper energy per unit *comoving solid angle* must satisfy $2\int a^3 I^2dt\ge a_0^3\max(0,\Delta-S_0)$. At $b=0.001$ all four starts need at least $3.83\times10^{-4}$ of this incident energy. With $b=0.0003$, the barrier is between **9.42 and 12.48 times** the inherited sheet density (rounded). Even the shallower $b=0.0002$ barrier costs **2.79 to 3.70 times** the inherited sheet energy density. With no incoming pulse the model therefore cannot cross either barrier from the registered initial state for as long as it keeps expanding. This analytic check covers times beyond a finite no-pulse simulation. The energy gate also records the largest $b$ that could conceivably be crossed with no new pulse at each endpoint. Multiplying the energy per solid angle by $2\pi^2$ gives the whole round shell's incident energy. Matching an incident-energy budget cannot guarantee absorption or crossing. If other sectors can release energy during activation, their initial energies and work must also be included.

## A control with an exactly calculable optimal waveform

An independent scalar receiver couples *linearly* to a passive wave port through $O=I-g\dot q$ with $g\ne0$. Take an initially stationary false vacuum, $H\ge h_{\min}>0$ and nonnegative constant radiation damping $\Gamma$. Its scalar equation is

$$
 \ddot q+(3H+\Gamma+2g^2)\dot q+U_q=4gI .
$$

For $d=3h_{\min}+\Gamma+2g^2$, completing the square in the power equation and applying Cauchy–Schwarz in time yields the finite-duration gate for a first crossing at time $t$,

$$
 \Delta+\dot q_b^2/2
 \le \frac{4g^2}{d}\int_0^t I^2dt'
 -\frac{d}{t}\left[Fb-\frac{2g}{d}\int_0^t I\,dt'\right]^2 .
$$

This also constrains short pulses with a poorly matched signed area. When $H=h_{\min}$ is constant the all-waveform fluence infimum is exactly $d\Delta/(2g^2)$ in the two-sided normalization. In fact,

$$
 2\int I^2dt=\frac{d}{2g^2}(E_{\rm end}-E_{\rm start})
       +\frac{1}{8g^2}\int(\ddot q-d\dot q+U_q)^2dt,\qquad E=U+\dot q^2/2 .
$$

The limiting trajectory runs the damped roll from the saddle into the false minimum backwards in time. It starts and ends at rest only in the infinite-time limit. We constructed finite open-loop pulses approaching that cost. Each uses a reversed downhill segment and two finite quintic joins matching displacement, velocity and acceleration. The joins start exactly at rest and finish at rest just beyond the saddle. The downhill reference and the driven receiver were integrated separately. This receiver is an analytic control with its own port and fixed expansion law. Its optimal waveforms have no presumed realization in the project's dynamical gauge sheet.

| Relative endpoint offset from saddle | Pulse duration in shell time | Measured incoming fluence divided by infimum |
|---:|---:|---:|
| 0.02 | 18.7704 | 1.03232 |
| 0.01 | 21.6074 | 1.00806 |
| 0.005 | 24.4058 | 1.00201 |

Here $V=0.111$, $b=0.001$, $F=\sqrt{A b}$ (false-state frequency one), $g=0.3$, $\Gamma=0.5$ and $H=0.4839954$. The two-sided fluence infimum is $2.6334\times10^{-9}$ in local density units. The finite-duration signed-area inequality was checked on the measured trajectory at its first crossing. This optimal-control identity concerns energy at the barrier. Heating and sustained radiation dominance after a crossing depend on separate physics. [Calculation](check.py) · [Numerical controls](results.json)
