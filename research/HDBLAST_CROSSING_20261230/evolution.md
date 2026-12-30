# Gravity where return directions overlap

[Study](README.md) · [Particle solver](cross.cpp) · [One returning cone](../HDBLAST_BACKSCATTER_20261230/evolution.md)

**Particles from different departures can pass through the same radius at the same time.** Each direction then contributes to the metric gradients that change the momenta of the others. The extra terms cancel in one sum over momenta. Omitting them still leaves a measurable error in the outer mass balance. Its sign and magnitude follow from the local spread in directions.

## Geometry and labels

Use unit AdS length, $G_{ab}-6g_{ab}=6T_{ab}$ and the [two-shell geometry](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md). Emitter proper age $u$ labels outgoing radial light cones in one gap. The metric is

$$
 ds^2=-a^2h\,du^2-2a\,du\,dr+r^2d\Omega_3^2,\qquad
 h=1+r^2-m/r^2 .
$$

The emitter and receiver have radii $s(u)$ and $R(u)$. Primes denote total derivatives in $u$. Extensive quantities use unit solid angle. The receiver has two identical faces. All transit quantities below refer to one gap. Initially the core is vacuum, the gap is empty with $m=8$, $s=1.8$, $s'=0$, $R=2$ and the receiver has zero density above tension. The [launch table](launch.csv) supplies fresh luminosity, emitter pressure divided by density and fresh charge rate as functions of emitter age.

Family $i$ contains particles leaving the receiver with inward normal speed $\mu_i(v)$ in its rest frame, $0<\mu_i\le1$. Here $v$ is the value of $u$ at departure. Tangential directions sample the local two-sphere uniformly. Thus there is tangential pressure even though the net tangential momentum vanishes. Fix an oriented great circle to describe one representative ray. Its radius and angular displacement are $x_i(u,v)$ and $\theta_i(u,v)$. Write the covariant momenta along $(u,r,\theta)$ as $(-K_i,-p_i,\ell_i)$ with $p_i>0$. The angular momentum $\ell_i$ is constant along a ray.

Write $C=\tau'$ for the receiver clock rate, $\sigma=9/8+\rho$ for its density including tension and $k=d\log R/d\tau$ for its expansion rate. With $m_R,a_R$ evaluated on the gap side,

$$
 k=\sqrt{\sigma^2-1-R^{-2}+m_R/R^4},\qquad
 X_R=R(\sigma+k),\qquad C=a_R X_R .
$$

Normalize departure energy to one. With $f_i\ge0$ the fraction of incident energy returned in family $i$, $f=\sum_i f_i\le1$, the data at $u=v$ are

$$
 x_i=R,\quad \theta_i=0,\quad p_i=\frac{1+\mu_i}{X_R},\quad
 \ell_i=R\sqrt{1-\mu_i^2},\qquad N_i(v)=\frac{f_i L_+}{C}.
$$

Here $L_+$ is the total radial luminosity emitted into the gap. The incident power per area is $I=L_+/(R^3 C^2)$, so $N_i\,dv=f_i R^3 I\,d\tau$ counts unit-energy packets. This weight is conserved in flight.

Dots denote derivatives at **fixed departure label**. The null constraint and Hamilton equations with time $u$ give

$$
 q_i=\frac{\ell_i^2}{p_i^2 x_i^2},\qquad K_i=\frac{ap_i}{2}(h+q_i),\qquad
 V_i=\dot x_i=\frac a2(q_i-h),\qquad
 \dot\theta_i=\frac{a\ell_i}{p_i x_i^2},
$$

$$
 \frac{\dot p_i}{p_i}
 =\frac12\left[(ah)_r+a_r q_i-\frac{2a q_i}{x_i}\right].
$$

The sign in the last equation follows from the canonical radial momentum $-p_i$. The label spacing $D_i=\partial_v x_i$ starts at $R'-V_i=C X_R\mu_i/(1+\mu_i)$. Require $D_i>0$ within each family. At an event $(u,r)$ solve $x_i(u,v_i)=r$ separately in every family present. **The labels $v_i$ generally differ.** A radial turn $V_i=0$ is regular. A fold $D_i=0$ invalidates this representation. The boundary rules below assume no second encounter with the receiver before the emitter.

## Stress and constraints at one event

The number current satisfies $a r^3 J_i^u\,dr=N_i\,dv_i$ and the contravariant time momentum is $p_i/a$. Thus each family's stress is its momentum outer product averaged over directions, multiplied by $N_i/(r^3D_i p_i)$. Define

$$
 B_i=\frac{N_i p_i}{D_i},\qquad B=\sum_i B_i,\qquad
 H=\sum_i B_i q_i,\qquad T=\sum_i B_i q_i^2 .
$$

Absent families have zero weight. Including the outgoing radial light gives

$$
 r^3 T_{rr}=B,\quad
 r^3 T_{ur}=\frac a2(hB+H),\quad
 r^3 T_{uu}=L_++\frac{a^2}{4}(h^2 B+2hH+T).
$$

Each orthonormal tangential pressure is $H/(3r^3)$. The spherical Einstein equations give the two radial constraints and the mass derivative at fixed radius,

$$
 \frac{a_r}{a}=\frac{2B}{r^2},\qquad m_r=2(hB+H),\qquad
 \partial_u m=-\frac{4L_+}{a}+a(h^2B-T).
$$

Equivalently $(am)_r=2a[(1+r^2)B+H]$. Within any one family $B_i\,dr=N_i p_i\,dv_i$, useful for integrating the constraints from the emitter outward. All families see the same $a,m$.

## How two directions affect one another

Substitute $h_r=2r+2m/r^3-m_r/r^2$ into the momentum equation. The terms proportional to $hB$ cancel, leaving

$$
 \boxed{\displaystyle
 \frac{\dot p_i}{p_i}=a\left(r+\frac{m}{r^3}-\frac{q_i}{r}
             +\frac{B q_i-H}{r^2}\right)} .
$$

The last numerator is $\sum_j B_j(q_i-q_j)$. Its self term vanishes. Where $q_1>q_2$ and only these two families overlap, the correction raises the first logarithmic momentum rate and lowers the second. This is gravitational coupling in a collisionless system. Splitting one family into identical copies at fixed total weight leaves the solution unchanged.

The mass derivative along family $i$ follows by adding $V_i m_r$ to the fixed-radius derivative,

$$
 \boxed{\displaystyle
 \dot m_i=-\frac{4L_+}{a}+a\sum_j B_j(h+q_j)(q_i-q_j)} .
$$

Weighting the corrections in these two boxes by $B_i$ and $B_i(h+q_i)$ respectively gives zero by pairwise cancellation. Weighting the mass correction by $B_i$ instead gives

$$
 \sum_i B_i(\dot m_i+4L_+/a)=-a W,\qquad
 W=BT-H^2=\sum_{i<j}B_iB_j(q_i-q_j)^2\ge0 .
$$

The one-family result $\dot m_i=-4L_+/a$ holds for a populated direction wherever $W=0$. A zero-weight probe in another direction can still feel that stream.

## The two boundaries

With emitter velocity $y=s'$, density $\Sigma$ and pressure $p_e$, put

$$
 A=\sqrt{1+s^2+y^2},\quad b=A-2s\Sigma,\quad X_s=b+y,\quad
 a_s=1/X_s,\quad m_s=s^2(A^2-b^2).
$$

For a transverse hit $x_i(u,v_{*,i})=s(u)$, differentiating this equation and projecting the momentum onto the emitter frame gives

$$
 v_{*,i}'=\frac{X_s^2-q_i}{2X_s D_i},\qquad
 E_{s,i}=K_i+p_i y=\frac{p_i(X_s^2+q_i)}{2X_s},\qquad
 \mu_{s,i}=\frac{X_s^2-q_i}{X_s^2+q_i}.
$$

Use these expressions for inward hits with $v_{*,i}'>0$. The returning powers $L_i=N_i(v_{*,i})E_{s,i}v_{*,i}'$ vanish before the respective first hits. The emitter reprocesses this energy into outward radial light. For prescribed fresh power $L$, the power and normal pressure are

$$
 L_+=L+\sum_i L_i,\qquad s^3P_s=L+\sum_i(1+\mu_{s,i})L_i .
$$

The receiver net flux and normal pressure per face are $j=(1-f)I$ and $P=(1+\sum_i f_i\mu_i)I$. Each returning intensity already counts energy crossing the wall, so pressure has one additional factor of normal speed. The shell equations with pressure $w\rho$ above receiver tension are

$$
 y'=A\left[\frac{3bp_e/s-P_s}{\Sigma}-2\Sigma\right]-s,\qquad
 \Sigma'=-L/s^3-3y(\Sigma+p_e)/s,
$$

$$
 R'=CRk,\qquad \rho'=C[2j-3(1+w)k\rho].
$$

If the same fractions partition a passive charge, the fresh charge rate $Q$ gives $Q_+=Q+\sum_i (f_i Q_+)(v_{*,i})v_{*,i}'$, summing over hits only. The receiver keeps $(1-f)Q_+$ per face per unit $u$. Energy shift factors apply only to the power.

## What detects a missing interaction?

For a diagnostic calculation multiply only the term $(Bq_i-H)/r^2$ in the boxed momentum law by $\lambda$. Full evolution uses $\lambda=1$. Setting $\lambda=0$ retains both radial constraints and the same ray velocities as functions of the instantaneous state, but drops the directional coupling in the momentum law.

**Radial momentum.** Since $\dot D_i=D_i\,\partial_r V_i$ on a smooth branch, packet conservation gives $\partial_u B_i+\partial_r(V_i B_i)=B_i\dot p_i/p_i$. Sum and integrate over the moving gap. The positive magnitude $\Pi=\int_s^R B\,dr$ of the integrated covariant radial momentum obeys

$$
 \Pi'=\frac{C R^3(P-j)}{X_R}-\frac{s^3P_s-L}{X_s}
      +\int_s^R a\left[\left(r+\frac{m}{r^3}\right)B-\frac H r\right]dr .
$$

The boundary terms follow from the departure momentum and $p_i=E_{s,i}(1+\mu_{s,i})/X_s$ at a hit. The interaction cancels from this equation. This check alone cannot detect its omission.

**Clock and angle.** The [geodesic identity](../HDBLAST_BACKSCATTER_20261230/angle.md) is sensitive to each direction separately. Define $\mathcal A_i=p_i D_i-\ell_i\partial_v\theta_i$. At departure, $\partial_v\theta_i=-\dot\theta_i$ and $\mathcal A_i=C(v)$. Differentiate at fixed label, using $\dot D_i=\partial_v V_i$ and constant $\ell_i$ along the ray. In $p_i\partial_v V_i-\ell_i\partial_v\dot\theta_i$ the terms involving $\partial_v p_i$ and $\partial_v\ell_i$ cancel. What remains is $-D_i$ times the geodesic momentum rate. Thus

$$
 \dot{\mathcal A}_i=(\lambda-1)\frac{a p_i D_i}{r^2}(Bq_i-H).
$$

For full evolution $\mathcal A_i$ keeps the departure clock rate. For two populated directions with unequal $q_i$, omission produces drifts of opposite signs at the same event.

**Mass compatibility.** Define the residual of the remaining Einstein equation by

$$
 \Delta=\partial_u m+\frac{4L_+}{a}-a(h^2 B-T).
$$

To see how the residual propagates, put $U_i=(h+q_i)B_i$. Then $m_r=2\sum_i U_i$ and $\partial_u m=-4L_+/a-2\sum_i V_i U_i+\Delta$. Differentiation gives

$$
 \partial_r\Delta=2\sum_i[\partial_u U_i+\partial_r(V_i U_i)]-4L_+ a_r/a^2 .
$$

Using $\dot q_i=-2q_i(\dot p_i/p_i+V_i/r)$, each bracket equals

$$
 B_i\left[2V_i\left(r+\frac{m}{r^3}-\frac{q_i}{r}\right)
       +(h-q_i)\frac{\dot p_i}{p_i}-\frac{\dot m_i}{r^2}\right] .
$$

Here $\dot m_i$ is the boxed mass expression **plus** $\Delta$. Substitution cancels the first term against the common part of the momentum rate. The two weighted identities $\sum_i B_i(h-q_i)(B q_i-H)=-W$ and $\sum_i B_i(\dot m_i+4L_+/a-\Delta)=-aW$ leave

$$
 \boxed{\displaystyle \partial_r(a\Delta)=\frac{2(1-\lambda)a^2}{r^2}W } .
$$

At a boundary moving with radial proper velocity $Y$, write $\beta=\sqrt{h+Y^2}$, $X=\beta+Y$ and $c=aX$. The returning intensity there is $F_i=B_i(X^4-q_i^2)/(4X^2 r^3)$ with inward speed $\mu=(X^2-q_i)/(X^2+q_i)$. Its contribution to the moving mass equation is $a B_i(h+q_i)(X^2-q_i)=4c r^3 F_i(\beta-Y\mu)$. Including radial light gives $\Delta_s=m_s'+4(bL+ys^3P_s)=0$ by the emitter equations. At the receiver this yields

$$
 \boxed{\displaystyle
 m_R'+4 C R^4(\sigma j+kP)
   =\frac{2(1-\lambda)}{a_R}\int_s^R \frac{a^2}{r^2}W\,dr } .
$$

Full evolution preserves the receiver mass law. If the coupling is omitted, the excess is strictly positive whenever populated directions with distinct $q_i$ overlap on a set of positive radial measure. All fields in that prediction belong to the same diagnostic solution. These identities assume smooth ordered families, or piecewise smooth transport with matching packet flux across moving fronts. They do not certify resolution of those fronts on a finite grid.
