# What sets the release field before the reservoir fills?

The compact emitting shell starts at radius 2 with the reservoir empty. The new scalar has no preferred position in its potential until the original scalar first reaches the rising ramp. On the central eightfold control this occurs at shell proper time 0.0116623382. By time 0.05 the model retains 99.36% of a small initial displacement of the homogeneous release field. Assuming the field starts exactly at the future high-energy minimum is a choice of physical state. The initial energy budget alone cannot justify it.

## Forces and power in the coupled model

Let $V_0=0.111$, $S(\phi)=V_{216}(\phi)/V_0$, $U(0)=V_0$, and $U(F)=0$. The potential is the single quantity $W=S U(q)$. The electromagnetic kinetic coefficient is $k(\phi)$ and the parity-odd coefficient is $h=2\lambda q S$. Use the native sign convention in which the local interaction in the action is $+hXB$, with electric field $X$ and magnetic field $B$. This term comes from a scalar times the gauge-invariant four-form $F_{\rm em}\wedge F_{\rm em}$. It has no direct metric stress in the classical action.

The new force on $q$ is $-S U'(q)+h_q XB$, with $h_q=2\lambda S$. The corresponding terms for $\phi$ are $-S_\phi U+h_\phi XB$, with $h_\phi=2\lambda q S_\phi$. The pre-existing force $k_\phi(X^2-B^2)/2$ and matter interactions still act on $\phi$. The reciprocal term in the evolution of electric displacement $D=kX$ is $-B\dot h$. Its power $-XB\dot h$ cancels the total axial power $XB(h_q\dot q+h_\phi\dot\phi)$ going to the two scalars. The two potential gradients account exactly for $\dot W$.

A useful local energy variable measures the new field's energy relative to the $q=0$ trajectory at the same $\phi$,

$$
e_q=\tfrac12\dot q^2+S[U(q)-U(0)],\qquad
\dot e_q=2\lambda S XB\dot q-(3H+\Gamma)\dot q^2+\dot S[U(q)-U(0)].
$$

The damping power $\Gamma\dot q^2$ enters the modeled radiation. The final term is the work of changing the potential shape at fixed $q$. This identity accounts for the reservoir only once even while it is being filled and discharged.

## Two independent checks from Faraday's law and the linear response

Write $Y=a^2 B$. The native Faraday equation gives $\dot Y=2aX$. The signed comoving axial impulse on $q$, **per unit coupling**, therefore obeys

$$
\int_0^T 2a^3 S X B\,d\tau
=\tfrac12[S Y^2]_0^T-\tfrac12\int_0^T Y^2\,dS.
$$

When magnetic flux is frozen, the two terms cancel exactly even if $S$ changes. At $T=0.05$ on the eightfold disabled-coupling trajectory, the endpoint term is 0.00331508 and the contribution subtracted as the reservoir fills is 0.00213569. The remaining signed impulse is 0.00117939. Integrating the left side from the sampled electric and magnetic fields gives a maximum discrepancy below $4.4\times10^{-7}$ of the maximum absolute integrated impulse across both meshes. This is the applied impulse before restoring force, damping and expansion affect the momentum.

At $q_i=\dot q_i=0$, $\lambda=0$, let $z=\partial q/\partial\lambda$ and $c=\partial q/\partial q_i$ at zero initial velocity. Differentiating the full equations gives

$$
\ddot z+(3H+\Gamma)\dot z+m_f^2 S z=2S XB,\qquad
\ddot c+(3H+\Gamma)\dot c+m_f^2 S c=0.
$$

Here $m_f=4$, $\Gamma=4$, and $(z,\dot z,c,\dot c)=(0,0,1,0)$ initially. At this expansion point $U'(0)=0$. The new contributions to stress, the axial power and reciprocal field response all begin at second order in a single small perturbation. These are consequently first variations of the full native system. A finite strong-coupling crossing requires the nonlinear solution.

| Shell time | Reservoir fraction $S$ on control | Response per unit infinitesimal $\lambda$, in saddle widths | Fraction of infinitesimal seed retained |
| --- | ---: | ---: | ---: |
| 0.015 | 0.022165 | 0.00002508 | 0.99999993 |
| 0.020 | 0.430112 | 0.009728 | 0.99997257 |
| 0.030 | 0.947748 | 0.237213 | 0.99928150 |
| 0.050 | 1.000000 | 1.659526 | 0.99360028 |

The fourfold and eightfold radial meshes differ by $4.68\times10^{-8}$ relative in the final driven derivative. Keeping every fourth recorded time knot changes the response by $9.70\times10^{-9}$ on the fourfold mesh and $8.93\times10^{-9}$ on the eightfold mesh. The full and thinned histories use the same 32,000 uniform RK4 time steps. Repeating with 8,000 and 16,000 steps bounds the measured change between consecutive resolutions at all four reporting times by $2\times10^{-12}(1+|y|)$ for each reported response $y$. A separate adaptive DOP853 integration checks each fixed-grid result within $3\times10^{-8}(1+|y|)$. Two further fourfold simulations integrated the full nonlinear equations at $\lambda=+0.01$ and $-0.01$. They reached $q/q_b=+0.01659541$ and $-0.01659510$. Their centered difference gives 1.659525555 per unit coupling, agreeing with the independent variational calculation within $10^{-9}$ relative. These numerical agreements apply to this control preparation and time interval.

## Degeneracy and a conditional quantum preparation requirement

During the initially empty phase $S=S_\phi=0$. Every constant $q_i$ with $\dot q_i=0$ gives the same initial fields, stress and forces. At $\lambda=0$, $q_i=0$ stays at the high-energy minimum as it forms, whereas $q_i=F$ stays at the zero-energy minimum with $W=0$. These are distinct exact homogeneous preparations. A friction term damps initial velocity and leaves the choice of constant position open.

An isolated homogeneous quantum scalar on the round three-sphere gives a reference scale for a preparation mechanism. Define $\mathcal N$ as the overall coefficient of the dimensionless canonical wall action in units of $\hbar$. In the precharge interval, set the bath and damping to zero for this reference problem. The homogeneous canonical momentum is $p=2\pi^2 \mathcal N a^3\dot q$ and is conserved. With $t_*$ the end of the flat interval, the exact commutator gives

$$
\Delta q(0)\,\Delta q(t_*)\ \ge\frac{1}{4\pi^2\mathcal N}\int_0^{t_*}\frac{d\tau}{a^3}.
$$

The integral is 0.00145961 on the eightfold trajectory. Localizing the field to an rms width at most one future saddle distance $q_b=1.49970\times10^{-6}$ on *both* slices requires $\mathcal N\ge 1.64\times10^7$. Narrowing both target widths by a factor of ten increases that minimum by a factor of 100. This is a necessary condition for the isolated single-mode benchmark. The precharge open system requires its own state and noise dynamics. Applying this estimate to a physical wall would also require its canonical action normalization.

## Reproduction

Run `python -I check.py --output reproduced.json` in this directory. The compact `history.npz` contains the native center zero-coupling controls for the fourfold and eightfold grids. Its six columns are shell proper time, scale factor, Hubble rate, original scalar, electric field and magnetic field. The standalone study regenerates both histories using the native producer. A different trace may be specified with `--input PATH`. The calculation interpolates these fields with cubic splines, solves the two variational equations on shared fourth-order Runge–Kutta grids, checks them with DOP853, integrates the Faraday identity independently on the recorded time knots, and compiles the native solver to rerun the two weak-coupling checks.
