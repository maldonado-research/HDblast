# Could the new scalar have stayed exactly at rest through the earlier pulse?

The radius-120 calculation initializes a new degree of freedom at its bare potential minimum with zero velocity. The earlier emitter calculation evolved the original driver and the electric and magnetic fields. We tested whether the new scalar could simply be appended at rest throughout that same earlier history. With either of the tested electromagnetic couplings held on, this construction fails an instantaneous field equation.

In the retained aligned mode, evaluate the scalar equation at $q=\dot q=0$ and $U_{,q}(0)=0$. Expansion and linear damping contribute zero. If $c=(k_{,q}(0)/2,\lambda)$, the unbalanced acceleration is

$$
 \ddot q=(X^2+B^2)\,u\!\cdot c,\qquad
 u=\frac{(X^2-B^2,\ 2XB)}{X^2+B^2}.
$$

Here $X$ and $B$ are the wall electric and magnetic amplitudes and $u$ is a unit vector. A constant pair of nonzero slopes can cancel the force at a single instant. Cancellation at two instants requires their rows to be parallel. The original driver's first barrier entry and exit provide two recorded orientations in each of the four inherited runs. The earlier gauge coefficient and radius-120 value are both $k_0=0.04$ at these comparison points. We evaluated all four combinations of the left and right saved samples around the two events. The minimum absolute determinant is **0.41858** after rounding down. The minimum over unit slope pairs of the larger normalized force is $\sqrt{(1-|u_1\cdot u_2|)/2}$, at least **0.21426**. The code constructs a slope direction attaining this minimum and checks the two-row identity. Both earlier samples are far inside the original integration interval, before radius 120. [Two archived inputs](../parent-inputs.sha256) · [All bracket combinations](results.json)

For the new even coupling we use $b=0.0002$, excursion 1, and for the axial coupling $b=0.0003$, $\lambda=200000$. Both use false-minimum frequency 4 in shell units. The table shows accelerations that those slopes would produce on the archived fields if the new scalar were exactly at rest there. “Entry” and “exit” refer to the **original driver's** first barrier. The event times range from about 0.01166 to 0.05339 after the earlier launch. Values below include both angular preparations, both grids and both saved sides.

| Hypothetical test field | At original barrier entry | At original barrier exit |
|---|---:|---:|
| Even coupling, $\ddot q$ at rest | 3,528–3,842 | 109–149 |
| Axial coupling, $\ddot q$ at rest | 2,060–2,197 | 604–666 |

Even the smallest ratio of these instantaneous accelerations to the maximum bare restoring force between the new minimum and saddle exceeds $3.35\times10^7$. The ratio measures the force at rest at a particular time. The duration of that force, the induced current and the changing field determine the subsequent motion. A separate early replay restores the responsive sheet and new scalar beginning at radius 2 while using the recorded incident wave and inherited background. Both benchmark fields cross their barriers in that local replay. The five-dimensional replay then evolved the finite radial region, its geometry, the emitter and both fields together from the original launch. With the inherited varying gauge coefficient, it reproduced early crossings for both interactions on both fine grids. The simulations stop at first crossing. [Instantaneous force calculation](check.py) · [Early local replay](../early/) · [Native five-dimensional replay](../native/)

## Can a later pulse move a field that stayed exactly cold?

Assume the two smooth coupling functions $k(q),h(q)$ depend only on this scalar, with $h_{,q}(0)=2\lambda$ in the wall convention. If $q=\dot q=0$ throughout the earlier history, its acceleration vanishes at both sampled orientations. The two-row result and $U_{,q}(0)=0$ then require $k_{,q}(0)=h_{,q}(0)=0$. At these slopes the scalar equations evaluated at $q=\dot q=0$ give $\dot q=0$ and $\ddot q=0$ for *every* finite electromagnetic pulse. For regular background and sheet evolution the smooth scalar equations have a unique local solution. Thus the exactly resting state remains there through each regular interval, including when a changed pulse shape might amplify a small nonzero perturbation.

A field that moves earlier and returns to the false well has a different history. Other possibilities include an explicit seed displacement or velocity, fluctuations that supply such a seed, or another dynamical field that changes the coupling law before the late pulse. Each requires additional initial data or dynamics. The argument concerns exact classical rest and does not bound the lifetime of a fluctuating false vacuum.
