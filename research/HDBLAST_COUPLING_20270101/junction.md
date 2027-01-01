# Can a lossless junction keep the return out of the bulk?

[Source and wall equations](https://github.com/maldonado-research/HDblast/blob/23c7ddc689e03138950bdf55bbd9e502b4a18e25/research/HDBLAST_PULSE_SOURCE_20270101/source/README.md) · [Reciprocal bound](reciprocity.md) · [Checks](junction.py)

**Yes, in a biased classical wave model with a quiet bath.** A three-port circulator sends the incident wave to a moving endpoint. The reflected wave goes to the bath. A wave incident from the bath would go straight back into the bulk. This last path is essential to energy conservation and limits the interpretation of complete absorption.

Work first on a stationary patch per unit proper area in wall time $t$. Take one prepared real bulk mode with signed amplitude $l$, so $l^2$ already includes both faces for the in-phase example. Orthogonal incoming modes are empty. Write $v=\dot\phi$ for the field velocity. The construction concerns the coupling $\gamma>0$. Any additional loss $\Gamma v^2$ is separate.

## Boundary action

Run three unit-speed lines outward in coordinate $z$ from a junction at zero. Label them bulk $B$, mechanical $M$ and bath $D$, in that order. The first and last are half-lines. The middle one ends at $z=d$ on the field. Let $q_i$ be the line fields and $Q_i=q_i(t,0)$. Take

$$
\begin{aligned}
 S={}&\frac12\sum_i\int dt\int_0^{d_i} dz\,
 (\dot q_i^2-q_i'^2)
 -\frac12\int dt\, Q^T G\dot Q \\
 &+\int dt\left[\tfrac12 v^2-U(\phi)+\sqrt\gamma\, q_M(t,d)v\right],\\
 G={}&\begin{pmatrix}0&-1&-1\\1&0&-1\\1&1&0\end{pmatrix},
 \qquad (d_B,d_M,d_D)=(\infty,d,\infty).
\end{aligned}
$$

Primes denote outward derivatives. Both terms linear in velocities drop out of the energy. The remainder is the field energy and the sum of line energies with densities $(\dot q_i^2+q_i'^2)/2$. Variation gives the wave equations. At zero the gradient terms contribute $+q_i'\delta Q_i$ and the skew coupling contributes $-\delta Q^T G\dot Q$. Thus

$$
 j=G e,\qquad e=\dot Q=a+b,\qquad j=q'(t,0)=a-b .
$$

Here $a$ and $b$ are the derivatives of the travelling profiles in $q=f(t+z)+g(t-z)$, evaluated at the junction. Incoming minus outgoing power is $e^T j=0$ summed over all three lines. Solving for the outgoing waves gives

$$
 b=P a,\qquad P=(I+G)^{-1}(I-G),\qquad
 (b_B,b_M,b_D)=(a_D,-a_B,-a_M).
$$

The two minus signs fix the orientation of the mechanical port. $P$ is orthogonal and $P^T\ne P$. Reversing the bias $G\to-G$ reverses the cycle. The action assumes this time-reversal breaking at fixed bias. The skew term does no work, and the origin and maintenance of the bias lie outside the model.

## What the field feels

At $d$ the line variation has the opposite boundary sign. Together with the last term of the action it gives

$$
 q_M'(t,d)=\sqrt\gamma\,v,\qquad
 \dot v+U_\phi=F,\qquad F=-\sqrt\gamma\,\dot q_M(t,d).
$$

Consequently the normalized effort and inward flow at this end are $-F/\sqrt\gamma$ and $\sqrt\gamma\,v$, with product $-Fv$. An equivalent displacement string $Y$ has $\dot Y=q_M'/\sqrt\gamma$ and $Y'=\dot q_M/\sqrt\gamma$, compatible by the wave equation. Its endpoint moves at $v$ and feels $-\gamma Y'$. The tension and mass per length both equal $\gamma$ in these units, so the wave impedance is $\gamma$.

For **zero length**, keep $Q_M$ as an independent junction variable, drop its line integral and use $q_M(t,d)=Q_M$ in the coupling. Its variation now imposes $(Ge)_M=\sqrt\gamma\,v$. The same wave algebra holds with $a_M,b_M$ auxiliary amplitudes. With $a_B=l$ and $a_D=h$, it gives $b_M=-l$ and $a_M=\sqrt\gamma\,v-l$, hence

$$
 \boxed{F=2\sqrt\gamma\,l-\gamma v,\qquad
 b_B=h,\qquad b_D=l-\sqrt\gamma\,v.}
$$

This holds for arbitrary instantaneous $l,v,h$, even at rest and at field turns. With $h=0$, the source power splits exactly as $l^2=Fv+b_D^2$. When $v=0$ all the incident power goes to the bath even though the force can be finite. When $l=0$ the bath receives $\gamma v^2$. For $v=l/\sqrt\gamma$ the wave delivers all its power to the field.

A line of **finite length** provides a check on the instantaneous limit. With compatible histories and unit propagation speed,

$$
 F(t)=2\sqrt\gamma\,l(t-d)-\gamma v(t),\qquad
 b_D(t)=l(t-2d)-\sqrt\gamma\,v(t-d),\qquad b_B(t)=h(t).
$$

The two travelling profiles store energy

$$
 E_M(t)=\int_{t-d}^t\!\left[l(s)^2+
 \big(\sqrt\gamma\,v(s)-l(s-d)\big)^2\right]ds,\qquad
 \dot E_M=l^2-Fv-b_D^2 .
$$

The delay costs storage even for perfectly lossless propagation. In the numerical check the same signed pulse and prescribed velocity give integrated work $-51/4$ at $d=1$ and $45/4$ at $d=2$, both for incident energy 16. In the first experiment the moving end supplies extra energy. These are local tests with prescribed motion. For the separate spring model one takes $d=0$ and uses the spring end velocity in place of $v$ at the port.

## What changes on an expanding wall?

Applying the zero-length law per proper area at every instant is an additional constitutive assumption. With the separate drag and immediate conversion of the outgoing bath power to wall radiation it gives

$$
 \dot v+3Hv+U_\phi=F-\Gamma v,\qquad
 \dot r+4Hr=b_D^2+\Gamma v^2
$$

for $h=0$. The local power balance follows exactly under this assumption. A stationary action alone gives no error estimate for using it over many expansion times.

In particular, multiplying the action above by a time-dependent area factor $A\propto R^3$ inside each time integral changes the variation. Writing $\alpha=\dot A/A=3H$, one obtains for $d>0$

$$
 q'(t,0)=G(\dot Q+\tfrac12\alpha Q),\qquad
 F=-\sqrt\gamma\,(\dot q_M+\alpha q_M)\big|_d .
$$

Even the lines then obey $\ddot q+\alpha\dot q-q''=0$. Establishing the instantaneous law on the evolving geometry would require a specification of the local degrees of freedom and their transport. Small travel time alone does not bound terms proportional to $\alpha Q$.

Finally, $b_D^2$ is an outgoing wave power. Isotropization, retention on the wall and the equation of state $p_r=r/3$ require further dynamics. For a populated bath the net deposition is $b_D^2-h^2$, and the bulk receives $h^2$ even if the mean of $h$ vanishes. A finite thermal reservoir can return fluctuations. A quantum model would also need vacuum fluctuations and a prescription for energy flux. Neither a quiet input nor the coherent drive follows from a null-dust stress tensor. The ideal lines assume unlimited bandwidth and the bulk line models only a boundary channel. The construction does not supply a bulk wave solution with gravitational backreaction.

Run `python3 -IB junction.py` with the Python standard library. It solves the junction equations in rational arithmetic, checks both bias directions and the force and power laws, and follows finite pulses through a line with nonzero travel time.
