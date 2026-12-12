# A second wave can push the switch

The [resistive model](mechanics.md) lets energy enter a load without a direct force from that load on the switch. Here the load is an internal wave with a specified action. Even before any echo, changing the coupling to this wave adds a force. After closure a returning internal echo can pass straight out of the donor.

## Change the action before solving for the waves

Keep the notation and the two choices of $U=\eta A$ from [the local equations](mechanics.md). Remove the resistive force. Add a unit lossless line $Y(s,\xi)$ for $\xi\ge0$ with the same free Lagrangian as $X$. Use the endpoint interaction

$$
\mathcal L_{\rm int}=(hD+\kappa Y)X_s,\qquad
\kappa(Z)=\sqrt{\gamma(Z)},\qquad
\gamma=\frac{1-h}{1+h},\qquad
C=h_ZD+\kappa_ZY .
$$

Here $Y$ in a boundary expression means $Y(s,0)$. Both lines have coordinates increasing away from the junction. Variation gives

$$
X_z=\frac{d}{ds}(hD+\kappa Y),\qquad Y_\xi=-\kappa w,\qquad
\ddot q+\nu^2 q=h d w,\qquad 2K_0\dot V=Cw,
\qquad w=X_s .
$$

The sign in $Y_\xi$ comes from the positive boundary variation $+Y_\xi\delta Y$ of the second free line. Write $I,T$ for its incident and departing time derivatives. Then $Y_s=I+T$ and $Y_\xi=I-T$, so

$$
T=I+\kappa w,\qquad
Y_s=2I+\kappa w,\qquad
w=\frac{2U-h\dot D-VC-2\kappa I}{1+\kappa^2},\qquad
S=w-U .
$$

The [two-line option in the solver](switch.py) takes $I=0$ and the initial internal line at rest with zero displacement. In that case $Y(s,0)=\int_0^s\kappa w\,ds'$. Thus the law depends on the history of the signed signal. At fixed $Z$ the extra wave gives exactly the same load on $X$ as the resistor. With free motion, $\kappa_Z Y$ changes the switch acceleration even at $V=0$ and contributes $V\kappa_Z Y$ to the boundary equation while moving. The two models can agree for a fixed position and disagree on whether the switch closes.

An initial offset matters. Shifting $Y$ everywhere by a constant $b$ changes the interaction by $b\kappa X_s$. This differs from a total time derivative by $-b\kappa_Z V X$. Thus a uniform zero-gradient background with zero free-wave energy can affect the switch. The initial value is part of the physical specification. Choosing another velocity-linear coupling that agrees at fixed $Z$ can also change the force. This action is one candidate.

## Onset and regularity

Write $\Delta=Z_f-Z_i$ and $l=(Z-Z_i)/\Delta$. For $0<l<1$,

$$
1-h=l^3(10-15l+6l^2),\qquad
\kappa_Z=\frac{-h_Z}{\kappa(1+h)^2}.
$$

Evaluating the polynomial for $1-h$ directly avoids cancellation near $l=0$. As $l\downarrow0$,

$$
\kappa=\sqrt5\,l^{3/2}+O(l^{5/2}),\qquad
\kappa_Z=\frac{3\sqrt5}{2\Delta}l^{1/2}+O(l^{3/2}/\Delta).
$$

At the first crossing $V=1$. With bounded $w$, zero initial $Y$ and no internal input, $Y=O(l^{5/2})$ there, so $\kappa_ZY=O(l^3)$ for fixed $\Delta$. At a later crossing the displacement can be nonzero. Even then $\kappa_Z$ tends to zero. Its derivative need not stay bounded, so convergence near a reversal requires a check. At $Z_f$ one has $\kappa=1$ and $\kappa_Z=0$. Both plateaus use $\kappa_Z=0$ explicitly.

## What is stored

The extra work rate on the switch is $V\kappa_ZYw$. The internal wave receives $T^2-I^2=\kappa w Y_s$. Therefore

$$
U^2-S^2=wX_z=h\dot D w+VCw+(T^2-I^2),\qquad
\int_0^s(U-S)\,ds'=[hD+\kappa Y]_0^s .
$$

These check energy and signed area separately. With $I=0$, the solver's field named `heat` integrates $\kappa^2w^2=\gamma w^2$. Here it is stored wave energy. The solver also records `line_work`, the integral of $V\kappa_ZYw$, already included in the switch work. Adding this integral again to the donor energy would double count it. The absolute impulse $\int|Cw|\,ds$ bounds $2K_0|V-1|$ for a free switch. Neither energy storage nor the absence of an incoming wave establishes thermal equilibrium.

**Pressure depends on the choice of material.** One compatible homogeneous choice for the internal subsystem assigns a fixed number of material elements per solid angle. Let $ds=N\,d\lambda$ and keep $\xi$ and the line length independent of donor radius. With the number per solid angle absorbed into the normalization, take

$$
S_Y=\tfrac12\int d\lambda\,d\xi\,
\left[N^{-1}(\partial_\lambda Y)^2-N(\partial_\xi Y)^2\right].
$$

Minus the lapse derivative gives $\tfrac12\int(Y_s^2+Y_\xi^2)d\xi$ per solid angle. At fixed material labels there is no explicit surface-volume dependence, so the homogeneous pressure contribution along the shell is zero. The local interaction $\int(hD+\kappa Y)\partial_\lambda X\,d\lambda$ has no explicit lapse or volume dependence when the endpoint coordinate $X$ is held fixed. A geometrical normalization of a physical bulk field could change this conclusion. The local construction does not derive that bulk coupling or its full gravitational stress.

The [TOE wave-capture study](https://doi.org/10.5281/zenodo.25113144) uses an internal coordinate on the receiving shell with a different action. Its propagation clock is conformal time and its internal wave pressure is a third of its energy density. Here we apply its method of varying the action before eliminating the waves and testing a finite return time. We use donor proper time and the fixed internal length stipulated above.

## A finite line with a reflecting end

Take $0\le\xi\le L$ with a perfect reflector at fixed $L$ and an initially empty line. In donor proper time $I(s)=\pm T(s-2L)$ with zero prehistory. A fixed displacement end gives the minus sign and a free end gives the plus sign. The mirror does no work. Energy can reach the mirror after one crossing while the junction still sees no return.

Since $\kappa=0$ up to $s_i=Z_i$ on the initial coast, there is no departure before $s_i$. To exclude echoes through a switch closure at $s_c$, it suffices that $2L>s_c-Z_i$. To cover a later comparison cut or any other donor time $s_*$, require $2L>s_*-Z_i$ instead. These are sufficient bounds. An input that vanishes for an additional interval can delay the first signal. For $Z_i=2Z_f/3$ and $s_*=1.25Z_f$, the latter condition is $L>7Z_f/24$, about $0.002425$ for the chosen $Z_f$. For the longer cut at $1.75Z_f$ one needs $L>13Z_f/24$ to satisfy the same conservative condition, with a threshold of about $0.004503$.

After forward closure $h=0$, $\kappa=1$ and $C=0$. The equations reduce to

$$
w=U-I,\qquad S=-I,\qquad T=U .
$$

The oscillators stay decoupled, yet an internal return exits at full power. To ignore such echoes for a later receiver event one must cover all donor times that can signal that event, or independently establish causal separation or loss of the returning signal. Receiver time cannot simply replace $s_*$ in the length bound. A finite reflecting line in communication indefinitely cannot justify permanent absorption.

There is a finite sufficient length for the whole **regular donor branch** under its assumed dynamics. Use the [pressureless junction law](../HDBLAST_RETURN_FEEDBACK_20261212/donor.md) while $R>0$ and $E>0$. Writing $v=\dot R$, both fluxes push inward, so $\dot v\le -R$. The angle $\theta=\arctan(v/R)$ obeys

$$
\dot\theta=\frac{R\dot v-v^2}{R^2+v^2}\le-1,\qquad
s<\pi/2+\arctan(v_0/R_0)
$$

since $\theta>-\pi/2$. For $R_0=0.999\times4.7$ and $v_0\simeq3.05534909$ the upper limit is about $2.14768105$. Thus a line of length $1.08$ excludes any internal echo on this branch, even if the switch never closes. The same bound can be restarted at a later state using the remaining time and the new angle. This neither guarantees regular evolution up to that limit nor models a continuation beyond the end of the branch.
