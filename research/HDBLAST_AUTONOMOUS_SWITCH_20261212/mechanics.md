# A switch that can slow down, stop or reverse

In the [earlier experiment](../HDBLAST_COHERENT_RETURN_20261212/mechanics.md) a chosen time profile turned off the waves. Here a moving part inside the donor changes the coupling. The wave can push that part back. The donor pays for its motion out of its initial energy. Closing the switch is an outcome to check.

## Local equations

Use donor proper time $s$, denoted by a dot. Work per unit solid angle in a fixed local frame. A real line $X(s,z)$ on $z\ge0$ has unit wave speed and impedance. At zero let $U$ and $S$ be the incident and departing time derivatives, so $w=X_s=U+S$, $X_z=U-S$ and the endpoint receives $wX_z=U^2-S^2$. The sign convention linking $U$ to the gap is given below.

Use unit-mass oscillators $q$, $\nu=\mathrm{diag}(\omega,4\omega)$, $d=(g_1,g_2)^T/\sqrt2$, $D=d^T q$. The switch has internal position $Z$, speed $V=\dot Z$ and inertia $2K_0>0$. Its speed has no interpretation as a radial velocity in spacetime. Use

$$
\mathcal L=\frac{\dot q^T\dot q-q^T\nu^2 q}{2}+K_0\dot Z^2
+\frac12\int_0^\infty(X_s^2-X_z^2)\,dz +h(Z)D X_s(s,0).
$$

Supplement this action with a resistive endpoint force $-\gamma(Z)w$, with no direct force from this load on $Z$. This is a constitutive assumption. One representation uses the Rayleigh function $\gamma(Z)w^2/2$ differentiated with respect to velocities only.

Variation of the line contributes $+X_z\delta X$ at zero. Integrating the interaction by parts in time gives the other endpoint term $-\frac{d}{ds}(hD)\delta X$. The equations are

$$
X_z=h\dot D+h_Z V D+\gamma w,\qquad
\ddot q+\nu^2 q=h d w,\qquad
2K_0\dot V=h_Z D w .
$$

Thus the line and the switch obey

$$
w=\frac{2U-h\dot D-h_Z V D}{1+\gamma},\qquad S=w-U.
$$

Both the extra term $h_Z V D$ and the feedback force $h_Z D w$ follow from varying the same interaction. Omitting just one would spoil energy conservation. For a related derivative of a switched coupling see [Lin, Eq. 7](https://arxiv.org/html/1806.00816#S2.E1).

Let $x=(\nu q,\dot q)^T/\sqrt2$ denote stacked coordinates and $c=(0,0,g_1,g_2)^T$. Then $\dot D=c^Tx$, $D=\sum_{i=1}^2 g_i x_i/\nu_{ii}$, and $\dot x=\Omega x+hcw/2$ with $\Omega x=(\nu x_{3:4},-\nu x_{1:2})^T$ in one-based indexing. The solver normalizes these coordinates by $\sqrt{E_0/2}$.

## What closes the switch

Take $h=1$ up to $Z_i=(1-p)Z_f$ and $h=0$ from $Z_f$ onward. Between them put $r=(Z_f-Z)/(pZ_f)$ and $h=r^3(10-15r+6r^2)$. Then $h_Z=-30r^2(1-r)^2/(pZ_f)$ in the transition, zero outside. Choose $\gamma=(1-h)/(1+h)$. This makes the direct reflection coefficient $(1-\gamma)/(1+\gamma)$ equal to $h$. The choice of profile and of the travel distance is an input.

* Before the transition $S=U-\dot D$ and $\ddot q+\nu^2q=d(2U-\dot D)$. With $Z(0)=0$, $V(0)=1$ the switch coasts to $Z_i$.
* In transit $\dot V$ can have either sign. At a stall the original equations remain regular. Dividing by $V$ to use position as the independent variable would miss a reversal.
* If the switch reaches $Z_f$ with $V>0$, it coasts forward. Then $w=U$, $S=0$, and the load takes all further input. The oscillators evolve freely. If it instead crosses back below $Z_i$ with $V<0$, it coasts the other way and full coupling continues. Both statements assume free motion beyond the specified transition, with no stops or restoring forces.

## Work and retained energy

The velocity-linear term cancels from the energy. With $H_{\rm load}(0)=0$,

$$
\frac{d}{ds}\|x\|^2=h\dot D w,\qquad
\frac{d}{ds}(K_0V^2)=h_Z V D w,\qquad
\dot H_{\rm load}=\gamma w^2.
$$

The donor starts with $\|x(0)\|^2=E_0/2$ and $0<K_0<E_0/2$. Assign the load energy to the donor. Adding the three work rates gives

$$
E=E_0/2-K_0+\|x\|^2+K_0V^2+H_{\rm load},\qquad
\dot E=wX_z=Q-P,\qquad Q=U^2,\quad P=S^2 .
$$

The kinetic store can decrease, so only $E_0/2-K_0$ is guaranteed by the initial reserve alone. A comparison that forces $Z=s$ needs an actuator. Its force on the switch is $-h_Z D w$, and a donor account powering it must gain $h_Z D w$ per unit time. With externally fixed motion the combined switch and account therefore carry $K_0+\int h_Z D w\,ds$. The comparison treats this as one work reservoir and checks its nonnegativity. A literal mass of inertia $2K_0$ would retain kinetic energy $K_0$ at fixed speed. A separate battery for such a mass would need its own reserve if the integral turns negative.

## Two signs with a fixed physical receiver

The [receiver](../HDBLAST_RESONANT_CAPTURE_20261212/mechanics.md) returns the derivative $bu-j$. Under the same sign-preserving transport as in the [earlier calculation](../HDBLAST_COHERENT_RETURN_20261212/general.md), its physical incident derivative at the donor is $-A$. Write $W$ for this physical line. Keep the departing derivative $S$ in both cases.

* For $\eta=-1$, take $X=W$. Then $U=-A$.
* For $\eta=+1$, choose the dual interaction at the donor. Define $X_s=-W_z$ and $X_z=-W_s$. These derivatives are compatible by the wave equation. They reverse the incident derivative and keep the departing derivative, so $U=+A$. In physical variables the endpoint law is $W_s+\frac{d}{ds}(hD)=\gamma W_z$, the forces on $q,Z$ are $-h d W_z,-h_Z D W_z$, and load power is $\gamma W_z^2$. At full coupling this is the tied endpoint $W=-D+\mathrm{constant}$. For $\gamma>0$ the endpoint may slip.

Thus $U=\eta A$ in both implementations, $|\eta|=1$, and $W_sW_z=X_sX_z$. Transforming the receiver as well would constitute a change of variables throughout. Here the receiver stays fixed. The relative sign of the interaction and its transport across the gravitating gap are physical assumptions. The two squared null fluxes cannot determine them.

## Can a lossless extra channel represent the load?

Yes, as an ideal local force law. Add a second unit line $Y$ on the same half-line and put $\kappa=\sqrt\gamma$. Replace the resistive force with the pair

$$
F_X=-\kappa Y_s,\qquad F_Y=\kappa X_s .
$$

The net work rate $F_X X_s+F_Y Y_s$ vanishes for every position. The new boundary equation $Y_z+\kappa w=0$ with zero incoming wave gives $Y_s=\kappa w$. This recovers the load on $X$ and sends power $\gamma w^2$ down $Y$. The integrated power counts as donor energy only if this is an internal channel with no return during the modeled interval. An external channel would change the junction bookkeeping. A lossless channel alone provides no thermalization mechanism.

For constant $\kappa$ the pair follows from adding $\kappa Y X_s$ to the action. For varying $\kappa(Z)$ the same action adds $-\dot\kappa Y$ to $F_X$ and $\kappa_Z Yw$ to the switch force. More generally, a velocity-linear endpoint term in these coordinates generates a skew force whose coefficient two-form is the exterior derivative of its coefficient one-form. The extra pair by itself would require $\kappa(Z)\,dY\wedge dX$, whose derivative is nonzero wherever $\kappa_Z\ne0$. Thus this simple action class cannot generate the variable pair alone. The resistive simulation assumes an ideal load with no such extra reaction. The [second-line test](line.md) keeps both terms. A material realization needs to justify that approximation.

## Why the earlier taper changes

The [previous taper](../HDBLAST_COHERENT_RETURN_20261212/general.md) used $S=hU-h\dot D$ and oscillator force $d h^2(2U-\dot D)$. Even where $D=0$, these two formulas cannot both follow for arbitrary states and incident waves from the present class of interactions. Replace $hD X_s$ in the action by $m(Z)D X_s$ and allow any finite nonnegative scalar load $\gamma(Z)$. At $D=0$ the coefficient of $-\dot D$ in $S$ and the coefficient of $2U$ in the force along $d$ are both $m/(1+\gamma)$. The earlier law requires $h$ and $h^2$, respectively, which differ for $0<h<1$. Holding the switch speed fixed does not remove this mismatch. This rules out an exact realization in this class only. Both prescriptions can satisfy energy accounting with their own storage assumptions.

These local equations address switch work. They still idealize an initially coupled source, a fixed local impedance and a pressureless donor. They do not derive a covariant matter action, finite bandwidth, a preparation mechanism for the internal motion or a cosmological origin.
