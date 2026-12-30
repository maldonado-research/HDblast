# Gravity, recoil and one cone of returning particles

[Study](README.md) · [Evolution code](cone.cpp) · [Three fitted quantities](run.py) · [Four fitted quantities](four.py) · [Clock and angle identity](angle.md) · [Independent probes](front.md)

**The returning particles gravitate while they travel.** Each departure time selects one inward normal speed in the receiver frame. Directions along the wall are distributed uniformly. Thus the tangential momentum cancels in the ensemble, while tangential pressure remains. A packet that reaches the emitter is converted to an outward radial stream. Its local energy is conserved at conversion and its change in normal momentum affects the recoil.

This extends Ricardo Maldonado's [radial model and numerical scheme](../HDBLAST_STREAMS_20261230/evolution.md) and uses the same [two-shell equations](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md). The radial limit permits a comparison with the earlier code, which evolves different ray variables.

## Clock, geometry and inputs

Use unit AdS length and $G_{ab}-6g_{ab}=6T_{ab}$. Emitter proper age $u$ labels outward light cones in a gap. For scale factor $r$ on the unit three-sphere,

$$
 ds^2=-a^2h\,du^2-2a\,du\,dr+r^2d\Omega_3^2,\qquad
 h=1+r^2-m/r^2 .
$$

Write $s,y=s'$ for the emitter radius and radial proper velocity, $R$ for the receiver radius, $\tau$ for its proper time, $C=\tau'$ and $k=d\log R/d\tau$. Primes denote total derivatives in $u$. The initial data are a vacuum core, empty gap with $m=8$, $s=1.8$, $y=0$, $R=2$ and zero stored receiver density above tension. The receiver faces two identical gaps. All extensive quantities are per unit solid angle.

The [launch data](launch.csv) come from the [earlier scalar calculation](../HDBLAST_STREAMS_20261230/checks.md) with its direct drive disabled. They prescribe the net luminosity $L$, emitter pressure ratio $w_e=p_e/\Sigma$ and signed outward charge rate $Q$ against emitter age. The solver linearly interpolates 4,129 knots on $[0,0.516]$. The source motion and gravity respond to the particles. The three input schedules themselves are external. The first linear segment of the table does not reproduce a quadratic launch asymptote.

## Reflection, absorption and boundary dynamics

Write $\Sigma$ for the emitter density and $\rho$ for receiver density above tension. Define

$$
 A=\sqrt{1+s^2+y^2},\quad b=A-2s\Sigma,\quad
 m_s=s^2(A^2-b^2),\quad X_s=b+y,\quad a_s=1/X_s .
$$

The initial positive $b$ is $\sqrt{h(0,s)}$. At the receiver,

$$
 \sigma=9/8+\rho,\qquad
 k=\sqrt{\sigma^2-1-R^{-2}+m_R/R^4},\qquad
 X_R=R(\sigma+k),\qquad C=a_R X_R.
$$

Use subscripts $s,R$ for the corresponding one-sided gap values. Let $L_-$ be returning power measured at the emitter and $\mu_s$ the absolute arriving normal speed there. Reprocessing sends out $L_+=L+L_-$. The incoming and outgoing normal loads add, so

$$
 s^3 P_s=L+(1+\mu_s)L_-,\qquad
 y'=A\left[\frac{3bp_e/s-P_s}{\Sigma}-2\Sigma\right]-s,\qquad
 \Sigma'=-L/s^3-3y(\Sigma+p_e)/s .
$$

On each receiver face, let $f$ be the constant fraction of incident energy returned in the local frame. Its inward normal speed is $\mu$ with $0<\mu\le1$. The incident power per area, net flux into the wall and normal pressure are

$$
 I=\frac{L_+}{R^3 C^2},\qquad j=(1-f)I,\qquad P=(1+f\mu)I .
$$

The reflected pressure contains one power of $\mu$ because $fI$ already measures energy **crossing** the wall. The local outgoing density into the gap is $fI/\mu$. The normal component of velocity is negative in the increasing-radius convention. The receiver follows

$$
 R'=CRk,\qquad \rho'=C[2j-3(1+w)k\rho] .
$$

Here $w$ sets the wall pressure $p_{\rm wall}=w\rho$ above tension. The default is $1/3$. The [four-quantity fit](four.csv) allows an independent constant $0\le w\le1$. It changes the work and stored energy. This is a phenomenological stress law with no microscopic equilibration model. Charge is a passive label throughout, including that fit. It generates no electromagnetic field and does not enter the equation of state.

## Traveling particles

Label a ray by the cone $v$ where it left the receiver. Use unit local energy there, radius $x(u,v)$, angular displacement $\theta$ along a great circle, covariant radial momentum $-p$ with $p>0$, conserved angular momentum magnitude $\ell$ and $q=\ell^2/(p^2 x^2)$. The other covariant momentum is $-K$ in the time direction. At release,

$$
 x(v,v)=R(v),\quad \theta(v,v)=0,\quad
 p(v,v)=\frac{1+\mu(v)}{X_R(v)},\quad
 \ell(v)=R(v)\sqrt{1-\mu(v)^2}.
$$

The weight in a label interval $dv$ is $N(v)\,dv$, with $N=fL_+/C$. This is the reflected energy in local unit-energy packets, since $R^3 f I\,d\tau=fL_+\,dv/C$. The weight is conserved during flight. The code also traces zero-weight rays to locate the leading front.

The mass shell gives $K=ap(h+q)/2$. Hamilton's equations at fixed label, using canonical momentum $-p$, give

$$
 x_u=\frac a2(q-h),\qquad
 \theta_u=\frac{a\ell}{p x^2},\qquad
 p_u=\frac p2\left[(ah)_r+a_r q-\frac{2aq}{x}\right].
$$

Here $p_u$ denotes the derivative of the positive variable $p$. The metric is evaluated at $r=x$. The coordinate velocity $x_u$ can pass through zero even when the ray moves inward relative to the sending wall. A turn is distinct from an intersection between neighboring rays.

## Einstein constraints

Assume the return trajectories form one ordered family with $D=x_v>0$. At release $D(v,v)=R'-x_u=C X_R\mu/(1+\mu)$. At fixed $u$ their number current obeys $a r^3 J^u_{\rm number}\,dr=N\,dv$. Since the time component of momentum is $p/a$, the return stress is the momentum outer product times $N/(r^3 Dp)$. Set $B=Np/D$. The full radial stress in the gap has components

$$
 r^3T_{rr}=B,\qquad r^3T_{ur}=B K/p,\qquad
 r^3T_{uu}=L_++B(K/p)^2.
$$

Each orthonormal tangential pressure is $Bq/(3r^3)$. Substitution in the spherical Einstein equations gives

$$
 \frac{a_r}{a}=\frac{2B}{r^2},\quad
 m_r=2(h+q)B,\quad
 \left.\partial_u m\right|_r=-\frac{4L_+}{a}+aB(h^2-q^2).
$$

In particular the mass derivative along a return ray is $-4L_+/a$. In the momentum equation the terms containing $B$ cancel between $(ah)_r$ and $a_rq$. The code advances the simplified momentum and integrates the two radial constraints over $v$,

$$
 p_u=ap\left(x+\frac{m}{x^3}-\frac{q}{x}\right),\qquad
 a_v=\frac{2aNp}{x^2},\qquad
 (am)_v=2aNp(1+x^2+q).
$$

The lapse and mass start at $a_s,m_s$. Until a ray reaches the emitter these values hold across the portion with no returning particles. Separately conserved outgoing radial light still travels there. With overlapping families at different $q$, the cancellation in $p_u$ would acquire contributions from the other families. This solver cannot be used through a fold or a second encounter with the receiver.

## Return through the emitter boundary

For $x(u,v_*(u))=s(u)$ differentiate the crossing condition and project momentum onto the emitter frame. Put $q,p,D$ at that crossing. Then

$$
 v_*'=\frac{a_s(X_s^2-q)}{2D},\qquad
 E_s=K+py=\frac{p(X_s^2+q)}{2X_s},\qquad
 \mu_s=\frac{X_s^2-q}{X_s^2+q},\qquad
 L_-=N(v_*)E_s v_*' .
$$

The charge emitted radially is $Q_+=Q+Q_-$. A ray carries $fQ_+(v)\,dv$, so $Q_-=fQ_+(v_*)v_*'$ with no extra energy shift. Before the first hit $L_-=Q_-=0$. Charge remaining on one receiver face increases at $(1-f)Q_+$. The reprocessed radial particles carry no tangential momentum in this model. An isotropic ensemble has zero net tangential momentum to start with, but a microscopic mechanism for the change of individual directions has not been specified.

## Integration and independent checks

[cone.cpp](cone.cpp) uses the explicit trapezoidal predictor and corrector on uniform $u$ steps, adding a ray at every step. The constraints use trapezoids in $v$, with six iterations to close the receiver endpoint and a relative clock consistency test of $2\times10^{-11}$. Crossing values are linearly interpolated within the bracketing cell. One trajectory is continued briefly with the nearest gap metric for this purpose only. The derivative $D$ at the crossing is estimated from a quadratic through the first three rays still in the gap. The method assumes smooth enough data for this short extrapolation. The code checks the ordering, positive lapse, $h>0$, the expanding branch and positive crossing speed. A positive sampled spacing does not certify the absence of folds between samples.

[run.py](run.py) checks independent integrations of

$$
 m_s'=-4(bL+ys^3P_s),\qquad
 m_R'=-4CR^4(\sigma j+kP),\qquad
 k'=C[R^{-2}-2m_R/R^4-3(1+w)\sigma\rho-2P].
$$

The energy checks use $(s^3\Sigma)'=-L-3s^2yp_e$ and $(R^3\rho)'=2CR^3j-3w\rho R^2 R'$. Net deposited energy and expansion work at the receiver count both faces. The incident, reflected, charge and pressure integrals count one face. The accumulated normal load is a local impulse integral. The solver compares the packet and charge integrals still in flight with the difference of their cumulative boundary rates. It also tests the [angular identity](angle.md) across adjacent labels and on two successive intervals of emitter hits. The [first-arrival control](front.md) uses a different evolution on an absorbing background. A front time in the zero-reflection run concerns a test ray. The sentinel $-1$ denotes no hit by age 0.516.

## Calibration and scope

The control runs use constant $\mu$. In both fits $\mu$ interpolates linearly from an initial to a final value over a fixed interval in departure label $v$, remaining constant outside. The [three-quantity fit](runs.csv) uses $0.060$ to $0.140$ and varies $f$ and the two speeds to match final $R,y$ and deposited energy. The [extended fit](four.py) uses $0.050$ to $0.095$ and also varies $w$ to match stored energy. The ramp timing changes between these experiments. In both, the last label to reach the emitter by the endpoint precedes the start of the ramp. Later departures affect receiver pressure and gravity while still in flight.

The target is the 1,280-cell scalar run with direct drive disabled. The fits use Newton steps with forward differences of size $10^{-5}$ at 2,064 time steps. Parameters are then held fixed at 4,128 and 8,256 steps. The coarse grid skips alternate input knots. The other two runs use every knot and then two steps per knot. These are endpoint calibrations followed by numerical refinement. They do not establish a unique fit, a shared equation of state with the scalar wall, or a prediction at new initial conditions. The [finite pressure test](pressure.md) separately examines which complete histories could agree.
