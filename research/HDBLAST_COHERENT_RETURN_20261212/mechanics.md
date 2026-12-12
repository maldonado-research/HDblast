# Two local interactions with the same isolated emission

What would select the sign of the returning wave? Even in a flat local frame, two conservative interactions give exactly the same free pulse from the source. They react differently once a wave comes back.

Use a single lossless line of unit impedance on $z\ge0$, in the rest frame of one donor. Let $W$ denote its real displacement. At the endpoint set $R$ and $S$ equal to the *time derivatives* of its incident and departing waves. Thus $W_t=R+S$ and $W_z=R-S$. In this note $R$ means an amplitude. The [gravitational calculation](general.md) uses $R$ for a radius.

The [single-channel receiver](../HDBLAST_RESONANT_CAPTURE_20261212/mechanics.md) sends out $bu-j$. Under sign-preserving transport of this derivative with positive clock and area factors, the donor sees $R=-A$, since the numerical convention uses $j-bu$ to define $A$. The signed donor output is $S=B$. These identifications are assumptions about propagation. Knowing the power cannot determine them.

Take two unit-mass oscillator coordinates $q$ with frequency matrix $\nu=\mathrm{diag}(\omega,4\omega)$, and let $d=(g_1,g_2)^T/\sqrt2$. Start with

$$
\mathcal L_0=\tfrac12(\dot q^T\dot q-q^T\nu^2q)
+\tfrac12\int_0^\infty(W_t^2-W_z^2)\,dz .
$$

The bulk variation contributes $+W_z\delta W$ at the endpoint. In both examples $x=(\nu q,\dot q)^T/\sqrt2$ denotes the stacked energy coordinates, with $c^Tx=d^T\dot q$. Compare with [the common oscillator law](general.md) on an interval where $h=1$.

## A fixed displacement relation gives $\eta=+1$

Constrain $W(0,t)=-d^Tq$. Variation of the endpoint and substitution of $W_z$ give

$$
S=-R-d^T\dot q,\qquad
\ddot q+\nu^2q=-dW_z=-d(2R+d^T\dot q).
$$

This is the ordinary tied endpoint with a choice of displacement orientation. For time-even displacement and time-even oscillator coordinates the constraint respects time reversal.

## A velocity interaction gives $\eta=-1$

Leave the endpoint free and add $(d^Tq)W_t(0,t)$ to $\mathcal L_0$. Integrating by parts in time gives $W_z=d^T\dot q$ at $z=0$. Varying $q$ yields

$$
S=R-d^T\dot q,\qquad
\ddot q+\nu^2q=dW_t=d(2R-d^T\dot q).
$$

The extra term is linear in a velocity. It changes the equations and cancels from the conserved energy. It is odd under time reversal if both coordinates are time even. Opposite time parities permit this interaction under time reversal. A microscopic model would have to justify the parities, or supply a physical origin for time-reversal breaking.

For either choice, $d\|x\|^2/dt=W_tW_z=R^2-S^2$. The line loses this same power at the endpoint. Substituting $R=-A$ gives exactly $x'=(\Omega-cc^T/2)x+\eta cA$ and $S=\eta A-c^Tx$. For $R=0$ even the signed wave is identical in the two realizations. The difference first appears when the source receives a return. Changing the name or sign convention of $A$ swaps the labels of the realizations without removing their physical difference.

One check on the relative sign is wave duality. Define a new displacement by $X_t=-W_z$ and $X_z=-W_t$. The wave equation ensures these derivatives are compatible. At the velocity-coupled donor, $X_t=-d^T\dot q$ gives the tied endpoint up to a constant, and the force becomes $-dX_z$. A change of variables on the entire line also transforms the receiver. Here we fix the receiver and change only the donor, which changes the relative sign.

## Scope and sources

* [Bertini, Noja and Posilicano](https://arxiv.org/abs/math-ph/0609017) study wave equations on a half-line coupled to finite-dimensional oscillators. The examples above use a local action in the same spirit.
* [Lin, Eqs. 1 and 6–9](https://arxiv.org/html/1806.00816#S2.E1) uses a derivative interaction for an oscillator mirror. Suppress the extra bath and take a stationary mirror, with the even field on the full line written as $\Phi(t,z)=W(t,|z|)/\sqrt{2}$. For one oscillator the choice $\lambda=-\sqrt{2}d$ gives the local velocity interaction above. Equation 7 also exhibits the derivative of the switching function.
* [Beutel, Zhou and Fan, Eqs. 25–28](https://arxiv.org/html/2611.25181#S2.E27) give analogous energy and time-reversal constraints for coupled modes. The tied-endpoint choice has real direct coefficient $-1$, output vector $-c^T$ and damping $cc^T/2$ in our first-order description. No astronomical source properties follow from this comparison.
* Initialize the interaction already coupled. The tied endpoint allows a constant offset to match the initial displacement. Suddenly turning on a derivative coupling with nonzero $q$ can launch an impulse. Both derivations keep $d$ fixed. Replacing $d$ by $d(t)$ in these actions introduces a term involving $\dot d^Tq$. Switching the coupling or adding a changing surface area needs further dynamics and an account of any work used to switch it. The finite window and the taper in [the simulation](check.py) are separate energy-balanced prescriptions. Neither their physical implementation nor the transport of a coherent sign through a gravitating gap is derived here.
