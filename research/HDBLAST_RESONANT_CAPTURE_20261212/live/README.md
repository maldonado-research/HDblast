# A classical field driven directly on the shell

The calculation uses dimensionless AdS units, the same tension normalization as the [storage study](../../HDBLAST_PULSE_STORAGE_20261212/field/) and energy per unit solid angle on a unit three-sphere. The receiver is a closed, spatially homogeneous shell of radius $a$. It begins at rest at $a_0=4.7$ with no material energy, then contracts in the gap of initial mass $\mu_0=a_0^2$. There is one identical emitter on each side. Each starts at $R_0=0.999a_0$, moving outward at the speed set by the dust junction. [The previous launch](../../HDBLAST_PULSE_STORAGE_20261212/field/check.py) supplies the mode data, initial positions, velocities, first-light delay and scalar potential. No particle population, mass-loss law or pair-production channel enters this calculation.

## From the source to the receiver

Use $s$ for source proper time and $\tau$ for receiver proper time. For each donor, $y$ is the four-component [two-oscillator state](../../HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/native/check.py) in energy coordinates, initially $(\cos\theta,\sin\theta,0,0)$. Write $\mathbf c$ for the damping vector stored as source.g in code. Until the specified end $s=4\pi/\omega$,

$$
E=\frac{E_0}{2}(1+y^Ty),\quad q=-\mathbf c\cdot(y_3,y_4),\quad P=-dE/ds=E_0 q^2/2.
$$

The drive adopts this sign for the symmetric channel. The null stress fixes only its square. With empty interior, let $v=dR/ds$, $\beta=\sqrt{1+R^2+v^2}$ and $\alpha$ be the donor rapidity minus $\log(E/E_0)$. Then

$$
v=\sqrt{1+R^2}\sinh[\alpha+\log(E/E_0)],\quad
\frac{d\alpha}{ds}=-\frac{R\beta}{1+R^2}-\frac{2E}{R^3},\quad
\mu=4E(\beta-E/R^2).
$$

Along each outgoing null ray, the donor and receiver clocks give

$$
B_s=\beta+v-2E/R^2,\quad B_w=a(1+e+H),\quad
g=ds/d\tau=B_s/B_w,\quad
j=g\sqrt{E_0/a^3}\,q,\quad F=j^2=2Pg^2/a^3 .
$$

After the last ray $j=0$ and the exterior mass stays fixed. The prescribed finite emission and sign are model inputs. [Bulk propagation](../bulk.md) explains their status.

## Receiver equations

A dot denotes $d/d\tau$. Set $H=\dot a/a$, $u=\dot\phi$, $e=V+u^2/2+r$ and $p=-V+u^2/2+r/3$. The symbol $r$ is the energy density assigned to isotropic radiation. In the default run the fraction $\eta$ of incident power in a channel orthogonal to the field is zero. For the controls we keep all power on the shell and let $j_a=\sqrt{1-\eta}\,j$. Define

$$
X=10^6\phi,\quad b=B\frac{(X^2+h^2)^{-1/10}}{1+(X/L)^2},\quad
Q=(j_a-bu)^2+\eta F,\quad (B,L,h)=(95,69,0.1).
$$

The [design calculation](../design/) motivates the choice. A [two-channel action](../mechanics.md) gives the aligned transfer law in a local, fixed frame. Extending the law to this expanding geometry and thermalizing the outgoing energy are additional assumptions. With $\gamma=1$ the equations used here are

$$
\dot u=2b j_a-(b^2+\gamma+3H)u-V'(\phi),\qquad
\dot r=Q+\gamma u^2-4Hr,
$$

$$
\dot H=a^{-2}-2\mu/a^4-(1+e)(3u^2+4r)-F,\qquad
H^2=e(2+e)+\mu/a^4-a^{-2}.
$$

The same $b$ remains active after illumination. The field loses power $b^2u^2$ even then. Adding the field and radiation equations gives $\dot e+3H(e+p)=F$. Thus with $W=\int a^3F\,d\tau$ the energy check is $a^3 e=W-\int p\,d(a^3)$. Here pressure_work stores the **negative** of the integral. The [null-coordinate solver](../independent/) stores the positive convention. The prompt and damping fractions divide the two integrated source terms in the radiation equation by $W$ at the last ray. Redshifting and pressure work make these distinct from the instantaneous share $r/e$.

For $z=\phi/d\le1$, $V=A z^2(3-2z)$ with $A=0.01272$, $d=0.0012$ and small-oscillation frequency $\sqrt{6A/d^2}=\sqrt{53000}$. For $0<x=(\phi-d)/w<1$, $w=0.00003$, use

$$
V=\tfrac12 m^2[\sqrt{2A/m^2}-w x^3(1-x/2)]^2.
$$

Beyond that shoulder, $V=m^2(\phi-\phi_{\min})^2/2$, where $m^2=0.0025$ and $\phi_{\min}=d+w/2+\sqrt{2A/m^2}$. This model has a localized degree of freedom by assumption. There is no calculation here of a bound-state spectrum, resonance width, quantum occupation or field localization.

## Integration and diagnostics

[check.py](check.py) uses SciPy DOP853 with source proper time through illumination, then receiver proper time. It follows the acceleration equation through the zero of $H$. First-ascent failure means $u$ reaches zero on the way up below the crest. A successful run must reach the shoulder exit, have a single change of sign of $H$ to positive through elapsed time 25 after the last ray and remain above radius 4.1. The post-tail speed check uses $e\le e_T(a_T/a)^6$ during contraction. With fixed mass the donor continues inward with growing speed. At a hypothetical contact outside the horizon the relative inward speeds at the same radius and mass order the two slopes on a common ray. The donor is faster. The separate null calculation also checks the surfaces.

After elapsed time 25, the code evolves the expanding root of the constraint with log radius ratio, log distance to the minimum, speed divided by that distance and log radiation density. The other solver continues the acceleration equation independently. Reported refinement error is the maximum difference in selected event quantities divided by the larger of one and the magnitude of the refined value. This is a numerical diagnostic. It need not bound the error between sample points.

The [results](results.json) include the profile columns in order of time since first light, $j$, $bu$, $\phi$, $W$ and integrated $a^3 Q$. Other event times use the last ray as zero. The stored arrays subsample the 1,025 diagnostics, while energy integrals are evolved as state variables. The change to the [initial solver](https://github.com/maldonado-research/HDblast/blob/aae3ccc30df901ee14d62112b49e8a9bb80d6cfd/research/HDBLAST_RESONANT_CAPTURE_20261212/live/check.py) adds the sampled minimum of $H$ and adjustable profile spacing for the [stability estimate](../robustness/). It leaves the equations and event criteria unchanged.
