# A local action for the assumed routing of wave energy

The scalar drive and missed power can arise together from a conservative boundary interaction in a fixed frame. This construction also reveals an extra assumption in the simulation. Sending the missed wave into a different channel with zero return to the source requires a special boundary condition.

## The single-channel ambiguity

Consider a real massless wave on $x\ge 0$ with unit wave speed and impedance. Write $W=W_{\rm in}(t+x)+W_{\rm out}(t-x)$ and denote the time derivatives of the two terms at zero by $j$ and $r$. The endpoint receives power $j^2-r^2$. Tie the endpoint to a scalar by $W(0,t)=B(\phi)$, $B'=b$, and set $u=\dot\phi$. Then $r=bu-j$ and the force on the scalar is $bW_x(0,t)=2bj-b^2u$. This is a version of a wave coupled to an endpoint oscillator, as in [Bertini, Noja and Posilicano, math-ph/0609017](https://arxiv.org/abs/math-ph/0609017). **This example sends the missed power back along the original line.** The scalar equation alone cannot tell us where the energy went.

## A two-channel example

Take two such half-lines $A,Y$, representing the incident channel and an auxiliary outgoing channel. A gyroscopic term couples their endpoints. For prior work on lossless nonreciprocal transmission lines and ideal gyrators see [Parra-Rodriguez and Egusquiza, arXiv:2010.12572](https://arxiv.org/abs/2010.12572), §3 and Appendix D. Here we add the displacement-dependent interaction with a classical scalar. In the boundary terms all fields are evaluated at $x=0$. The action is

$$
S=\int dt\left[
\frac{u^2}{2}-V(\phi)
+\frac12\sum_{W=A,Y}\int_0^\infty dx\,(\dot W^2-W_x^2)
+\frac{\lambda}{2}(Y\dot A-A\dot Y)+B(\phi)(\dot A+\dot Y)
\right].
$$

The last two terms are linear in velocities. They contribute zero to the conserved energy, which consists of the scalar and the two free-wave energies. Variation gives the free wave equations away from zero and

$$
A_x-\lambda\dot Y-bu=0,\qquad Y_x+\lambda\dot A-bu=0,\qquad
\dot u+V'=b(\dot A+\dot Y).
$$

Let $j,h$ denote the incoming time derivatives and $r_A,r_Y$ the outgoing ones. Substituting $A_x=2j-\dot A$, $Y_x=2h-\dot Y$ gives

$$
\begin{pmatrix}1&\lambda\\-\lambda&1\end{pmatrix}
\binom{\dot A}{\dot Y}
=\binom{2j-bu}{2h-bu}.
$$

At $\lambda=1$ this yields

$$
r_A=\dot A-j=-h,\qquad r_Y=\dot Y-h=j-bu,\qquad
\dot u+V'=2bj-b^2u.
$$

The energy identity holds for arbitrary $h$,

$$
j^2+h^2-r_A^2-r_Y^2=2bju-b^2u^2
=\frac{d}{dt}\left(\frac{u^2}{2}+V\right).
$$

Thus the auxiliary line can return energy directly to the incident line. For $h=0$ there is no return and the second channel carries precisely $(j-bu)^2$, including emission $b^2u^2$ after the incident wave ends. This realizes the fully aligned transfer law locally. Expansion and the separate damping $\gamma$ are excluded from this action.

## What it costs

* **Directionality.** At $b=0$ and $\lambda=1$ the scattering map is $(j,h)\mapsto(-h,j)$. Its matrix is orthogonal and antisymmetric. For $b\ne0$ the scalar is driven by $j$ alone. With ordinary time-even coordinates and fixed couplings, reversing time changes the sign of the velocity-linear terms. This is nonreciprocal routing for those port conventions. A microscopic model would have to specify the field parities and the origin of such a coupling. An alternative symmetry that transforms the channels or the background would need its own analysis.
* **Tuning.** For $h=0$ one finds $r_A=[(1-\lambda^2)j+(\lambda-1)bu]/(1+\lambda^2)$. Only $\lambda=1$ eliminates return for arbitrary $j$ and $bu$ in this family. For $\lambda=1+\delta$, the leading returned power is $\delta^2(j-bu/2)^2$ at fixed $j,bu$. A returning wave would change the assumed bulk energy flow.
* **Geometry and matter.** These are ideal one-dimensional continua in a fixed local frame. The auxiliary line has no incoming excitation in the simulation. Its outgoing power is assigned to wall radiation. The action supplies neither that stress tensor nor equilibration. Weighting the entire boundary action by a time-dependent volume would generate extra terms on variation. Extending this example to an expanding gravitating shell requires a covariant model of both channels and their junction conditions.

This is an existence example for local classical energy accounting. It leaves open whether the required directionality, bandwidth and energy retention can be realized by the cosmological fields.
