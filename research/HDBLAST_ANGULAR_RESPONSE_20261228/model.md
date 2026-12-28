# Angular motion with gravity and a returning wave

[Summary](README.md) · [Linear patterns](angular.md) · [Degree five](pair.md) · [Degree four](compatible.md) · [Reproduction](checks.md)

The [previous emitter](../HDBLAST_AUTONOMOUS_SOURCE_20261228/material.md) has a clock $\chi$, internal phase $\theta$, a unit vector with 64 real components and a coupling to two copies of a bulk scalar multiplet. All units, initial data, fitted functions and junction conventions are those of [the two-shell calculation](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md). The change is to let the unit vector move in the space of angular patterns. This is an internal angle. It measures neither the inclination of a ray nor a change in the shell's shape.

## Linearized equations with the constraints imposed

Let $N$ be the original degree-seven unit pattern on $S^3$. The [mixed derivative test](angular.md) gives lower-degree vectors $X$ with zero first-order stress in every component. For each such direction set
$$
 \delta N=z(u)X,\qquad \delta\Phi_i=f_i(u,r)X,\qquad
 \nu_\ell=\ell(\ell+2).
$$
Use zero initial metric perturbation and no independent gravitational wave. Vanishing first-order stress in the bulk, emitter, wall and normal flux permits zero metric, shape, density, phase and clock perturbations for the whole linear calculation. The background metric is dynamical. The test imposes a sufficient condition on the perturbations and excludes many other channels, including general bending.

Let $W$ be the original pair of source traces and $F$ the outward driving force in copy space. Write $\kappa$ for the extra quadratic coefficient, $L=F+\kappa W$ and $c_N=2G_0 e^2/63$ with $G_0=3\times10^{-6},e=1.8$. Denote the new pair of traces by $h=f(u,s)$. The angular block of the interaction Hessian per $|X|^2$ has entries
$$
 \begin{pmatrix}L\cdot W&-L^T\\ -L&\kappa I_2\end{pmatrix}.
$$
The upper left term comes from the unit constraint. Differentiating the field force and projecting the orientation equation yields
$$
 h'=Lz-\kappa h+(b+s')f_r|_s,\qquad
 z''+3(s'/s)z'=(63-\nu_\ell)z/s^2+L\cdot(h-Wz)/c_N .
$$
Here and below $u$ is source age, primes on traces are total derivatives and $b$ is the positive exterior normal derivative of the radius. In the gap $f$ obeys the same radial equation as the background with eigenvalue $\nu_\ell$ and the same reflection law. See the [Hessian and transport check](transport_check.py). At equal degree $z=1$ and $f=\psi$ give an exact solution, including when the wall reflects. It is a useful sign and normalization test.

We excite the pattern with unit initial displacement and zero velocity, with zero bulk data. A second evolution starts with unit velocity instead. Unit here denotes a derivative with respect to a small parameter. A linear gain of $10^{11}$ cannot be interpreted as a finite angle. The [rotating trace calculation](lag.md) illustrates how a delay between $h$ and $Wz$ can drive rapid growth. It omits bulk propagation, so it provides no stability criterion for the full evolution.

## Finite disturbances in the same material

For either special partner, degree five or degree four, form the unit pattern $M=N\cos\alpha+X\sin\alpha$. The [pointwise polynomial identities](pair.md) or [existence certificate](compatible.md) ensure that this spans an exact sector with spherical total stress even when $\alpha$ becomes large. The two choices are separate experiments. They cannot automatically be superposed. All 64 field components are retained.

Write $\Phi_i=\psi_i N+f_i X$. Use $W,Z$ for the two pairs of traces. In the material potential denote the fitted height by $V$, the fitted displacement and force by $D,B$ after rotation by $O(\theta)$ into the lab copy frame. Define
$$
 P=W\cos\alpha+Z\sin\alpha,\quad T=Z\cos\alpha-W\sin\alpha,\quad
 x=B\cdot(P-D)/V,\quad L=(1-4x^3)B+\kappa D .
$$
The same interaction and forces are
$$
 U=V(1-x+x^4)+\tfrac12\kappa\big(|P-D|^2+|T|^2\big),\qquad
 F_7=L\cos\alpha-\kappa W,\quad F_\ell=L\sin\alpha-\kappa Z .
$$
Denote $\lambda=63$, $\nu=\nu_\ell$, $Q=I\theta'$ and $I=0.001$. The surface equations follow from variation or the [energy and torque identities](nonlinear_check.py),
$$
 \begin{aligned}
 (s^3c_N\alpha')' &= s c_N(\lambda-\nu)\cos\alpha\sin\alpha+s^3 L\cdot T,\\
 (s^3Q)'&=-s^3 P\times L,\qquad (s^3\chi')'=-s^3 U_\chi,\\
 G &= \frac{c_N}{2s^2}(\lambda\cos^2\alpha+\nu\sin^2\alpha),\qquad
 K=\tfrac12(\chi'^2+Q^2/I+c_N\alpha'^2),\\
 \Sigma&=K+G+U,\qquad p=K-G/3-U.
 \end{aligned}
$$
In particular $U_\alpha=-L\cdot T$. Since $T$ is in the lab frame, $\partial_\chi |T|^2=0$ at fixed fields and angle. The conserved phase rotation is global. $P\times L=P_1L_2-P_2L_1$.

## Solving gravity again

Write $\phi_7=\psi$, $\phi_\ell=f$ and sum over both degrees and both copies in the stresses. Use an AdS radius of one, $G_{ab}-6g_{ab}=6T_{ab}$, and
$$
 ds^2=-aH\,du^2-2a\,du\,dr+r^2d\Omega_3^2,\quad
 H=a(1+r^2-m/r^2),\qquad A=\sqrt{1+s^2+s'^2},\quad b=A-2s\Sigma.
$$
For $q_j=\partial_r\phi_j$ and $D_\Omega=\sum_j\nu_j|\phi_j|^2$ the radial constraints and wave equations read
$$
 a_r=2ra\sum_j|q_j|^2,\quad m_r=2r^3[(H/a)\sum_j|q_j|^2+D_\Omega/r^2],
 \quad 2q_{j,u}=H q_{j,r}+(H_r+3H/r)q_j-3\phi_{j,u}/r-a\nu_j\phi_j/r^2.
$$
The source imposes $a_s=1/(b+s')$, $m_s=s^2(A^2-b^2)$, and $v_j=d\phi_j(u,s)/du=F_j+(b+s')q_j|_s$. Its flux and normal pressure are distinct,
$$
 J=\sum_j F_j\cdot v_j,\qquad
 P_n=\tfrac12\left(\sum_j[|v_j|^2+|F_j|^2]-D_\Omega(s)/s^2\right).
$$
The two junction relations and the mass equation give
$$
 s''=A[(3bp/s-P_n)/\Sigma-2\Sigma]-s,\quad
 (s^3\Sigma)'=-s^3J-3s^2s'p,\qquad m_s'=-4s^3(bJ+s'P_n).
$$
These distinguish normal force, expansion work and change in gravitational mass. At the receiver take tension $9/8$ and a component with $p_R=\rho/3$. Set $\sigma=9/8+\rho$, $k=(\sigma^2-1-R^{-2}+m_R/R^4)^{1/2}$, $C=d\tau/du=a_R R(\sigma+k)$, $R'=CRk$. Here $k$ is the Hubble rate in receiver proper time $\tau$. On **each** face impose
$$
 S_j=(2\phi_{j,u}-Hq_j)_R/C,\qquad R(\sigma+k)q_j|_R=\eta S_j .
$$
Then $J_R=(1-\eta^2)\sum_j|S_j|^2/4$ and $P_R=(1+\eta^2)\sum_j|S_j|^2/4-D_\Omega(R)/(2R^2)$. Per interior $m_R'=-4CR^4(\sigma J_R+kP_R)$. For two identical contributions the local radiation budget is
$$
 (R^3\rho)'=2CR^3J_R-R^2\rho R'.
$$
The calculation assigns all net incoming energy to this component. It has no microscopic prescription for entropy production or wall charge storage. The earlier opposite-charge convention can cancel the total arrival charge without specifying its transfer mechanism.

## Initial conditions and comparison

Start with the previous empty scalar gap, $m=8$, $s=e$, $s'=0$, $R=2$, $\rho=0$, $\chi=\theta=Q=0$. Specify $\alpha(0)=\epsilon$, $\alpha'(0)=0$. Hold the initial surface density fixed by setting $\chi'(0)=\sqrt{2(\Sigma_0-U_0-G(0))}$ on the positive branch. The energy change from $G$ is quadratic in $\epsilon$ and below double precision relative to the total for the smallest seeds. The two scalar amplitudes are evolved separately so their tiny initial difference is never recovered by subtracting two large fields. Reflection is switched from zero to $+0.05$ in amplitude for each control. The two preparations have the same initial total energy by construction, with different subsequent waveforms.

After symmetry reduction, changing $\epsilon$ to $-\epsilon$ reverses $\alpha,f$ and leaves scalar energy densities invariant. This parity and the degree-seven rotation test are useful checks. None of this establishes an instability to arbitrary nonspherical gravitational perturbations. A nonzero internal angle need not produce a geometrically distorted shell.
