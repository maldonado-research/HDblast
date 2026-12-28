# Building a local emitter with an internal clock

[Study](README.md) · [Gravity and propagation](gravity.md) · [Implementation](source.py) · [Symbolic checks](junction.py)

**Question.** The [earlier solution](../HDBLAST_FIRST_RECOIL_20261227/nonlinear/README.md) sets the power and adjusts the pressure using the field. Is an external agent needed to do this? A prepared classical surface can encode a prescribed path in a time-independent interaction. The construction below supplies the stress, the outgoing force, a clock and a charge balance. It requires prior knowledge of the path. Its coefficients are fitted functions, so reproducing that path says little about how a natural shell would behave.

## What lives on the shell?

Use the earlier units and the outward normal from the AdS core toward the gap. Proper age is $u$, shell radius is $s(u)$ and primes denote $d/du$. Take two copies of a full real multiplet of index $n$, with $m=n^2$ and $\lambda=n^2-1$. The bulk action for the fields is canonical, with no field on the core side. Write their traces as $\Phi_i^A=W_i N^A$ for $i=1,2$. The full local model allows other traces. This form defines the symmetric sector we solve.

The surface has a real clock field $\chi$, phase $\theta$ and unit material vector $N\in S^{m-1}$. For the symmetric solution take $N^A=Y^A/n$, where the $Y^A$ are an orthonormal real basis of degree $n-1$ on the unit three-sphere with uniform probability measure. The addition theorem gives $N\cdot N=1$ and $\nabla_a N\cdot\nabla_b N=\lambda\gamma_{ab}/3$ in angular coordinates. The vector obeys $\Delta N=-\lambda N$. It is a dynamical sigma model field with a specified initial pattern. For the symmetric solution its wave equation projected orthogonally to $N$ vanishes, since the angular Laplacian and the interaction force are both parallel to $N$. The clock and phase are spatially uniform.

Take surface Lagrangian density in signature $(-+++)$
$$
 {\cal L}_s=-\tfrac12(\partial\chi)^2-\tfrac12 I(\partial\theta)^2
 -\tfrac12 c_N(\partial N)^2-U(\chi,\theta,N,\Phi),\qquad I,c_N>0 .
$$
The unit constraint can be imposed by a multiplier with vanishing on-shell Lagrangian. Define
$$
 G=\frac{c_N\lambda}{2s^2},\quad Q=I\theta',\quad
 T=\frac{\chi'^2+Q^2/I}{2},\qquad
 \Sigma=T+G+U,\quad p=T-G/3-U.
$$
The texture pressure follows from its isotropic gradient tensor. Its cost enters the pressure deficit as $(\Sigma-p)/2=U+2G/3$. With nonnegative $U$ the total surface stress satisfies the dominant energy condition. The work floor in this experiment is tested on $U$ itself. There is no separate thermal bath in this action.

## An inverse construction

Let $v=W'$ and $F=-\nu\Phi$ in radial amplitude notation, where $\nu\Phi$ denotes the derivative in the outward unit normal direction. At the inner end the normal pointing **out of the scalar domain** is $-\nu$. Varying the bulk and surface actions therefore gives $F=-\partial_W U$ in the symmetric sector. The outward power is $J=v\cdot F$. Use $a\times b=a_1 b_2-a_2 b_1$. A common rotation of the two bulk copies accompanied by the same shift of $\theta$ preserves the interaction below.

**Conditional statement.** Suppose a differentiable symmetric target solves the field and junction equations on a fixed time interval, with $\Sigma'=-3s'(\Sigma+p)/s-J$. Integrate
$$
 (s^3Q)'=-s^3 W\times F,\qquad \theta'=Q/I.
$$
Suppose
$$
 V=(\Sigma-p)/2-2G/3>0,\qquad
 \chi'=\sqrt{2(\Sigma-G-V)-Q^2/I}>0 .
$$
Use $\chi$ as the independent variable along the target. With $O$ the planar rotation matrix set $D(\chi)=O(-\theta)W$, $B(\chi)=O(-\theta)F$, and express $V$ as a function of $\chi$. Assume the resulting functions are continuously differentiable, or work piecewise with matching first derivatives. This defines a material on the sampled clock range. It places no constraint on a continuation outside it.

For any nonnegative constant $k_s$, put
$$
 d_i^A=\sum_j O(-\theta)_{ij}\Phi_j^A-D_i N^A,\qquad
 x=\frac{\sum_{i,A} B_i N^A d_i^A}{V},\qquad
 U=V(1-x+x^4)+\tfrac12 k_s\sum_{i,A}(d_i^A)^2 .
$$
The quartic has minimum $1-3/4^{4/3}>0$. At the target $d=0$, $U=V$, $-U_W=O(\theta)B=F$ and $U_\theta=W\times F$. No external time argument appears. The phase equation holds by construction. The clock equation follows by differentiating the total energy. Indeed $G'=-2s'G/s$, $U'=U_\chi\chi'+U_\theta\theta'-J$, so
$$
 0=\Sigma'+3s'(\Sigma+p)/s+J
   =\chi'\left(\chi''+3s'\chi'/s+U_\chi\right).
$$
Strict monotonicity gives the last Euler–Lagrange equation. This proves a solution along the assumed history. It proves neither uniqueness nor stability. The interaction fixes only a value and first derivatives there. Its curvature can change with $k_s$ while those data stay fixed. This is why a different wall can distinguish candidate materials.

**Analytic example.** Use the [index-3 opening solution](../HDBLAST_FIRST_RECOIL_20261227/nonlinear/README.md) on its regular near-source wedge through age 0.1. Take a zero second copy and $Q=0$, $G=3\times10^{-6}$. The earlier bounds give $V_{\rm eff}>9\times10^{-6}$, $V_{\rm eff}<\Sigma/2$ and $\Sigma>0.192$. Hence $V=V_{\rm eff}-2G/3>7\times10^{-6}$ and $\chi'^2=2(\Sigma-V_{\rm eff}-G/3)>0.191$. The clock test succeeds throughout that interval for the regular branch, using one-sided data at launch. This argument applies to the analytic path. The full two-shell example below uses a different index and numerical input.

## An experiment after calibration

For index 8 use $s(0)=e=1.8$, $G(0)=3\times10^{-6}$, $I=0.001$, $\chi(0)=\theta(0)=Q(0)=0$. In the design run only, keep $s=e$ and the [earlier energy current](../HDBLAST_FIRST_RECOIL_20261227/force.md) $J=w\Sigma(g-8\Sigma)$, with $w=1$ after age 0.1. Impose no reflection at the receiving wall. With $L=b\psi_r|_e$ in the [outgoing coordinates](gravity.md), choose
$$
 u_d=(\cos 60u,\sin 60u),\quad
 v=\tfrac12 u_d\left[u_d\cdot L+\sqrt{(u_d\cdot L)^2+4J}\right],\qquad F=v-L.
$$
Thus the **direction of velocity in field space** rotates. There is no physical spin of the shell. Compute $V=e[J_0-P]/(6b)-2G/3$ using the actual scalar pressure $P$ and $J_0=\Sigma(g-8\Sigma)$. This is the static temporal junction, including the texture. The final clock interval extends through design age 0.522 so all tests through 0.52 stay inside it. Save every sixteenth step as [523 material samples](material.csv). Use not-a-knot cubic splines in $\chi$. The Bernstein control values on each spline segment bound the fitted $V$ above $2.8\times10^{-5}$. This bound concerns the fitted function, independent of the discrete time checks.

In the forward calculation release the radius, evolve the momenta and determine $J,P$ from the boundary and bulk. The only shared inputs are the material functions, constants and initial data. There is no programmed trajectory in the forward equations. The reference has $Q(0.52)\simeq-0.001577$ per emitter area, so the phase accounts for about 0.00124 in energy density at that age. The positive kinetic energy of the clock is crucial. Treating it as an equilibrium stiff fluid would reintroduce the [entropy problem](thermal.md).

## A warning about angular stability

At the initial instant $D=B=\Phi=0$, so the interaction contributes no restoring force for changes of the pattern alone. Freeze the metric and the other fields. For a constant unit vector $c$, let $h=c\cdot N$ and $X=c-hN$. Vary the unit map along pointwise great circles with initial tangent $X$. The second variation of gradient energy per area is
$$
 \frac{c_N}{e^2}\left\langle |\nabla X|^2-\lambda |X|^2\right\rangle .
$$
Orthonormality gives $\langle h^2\rangle=1/m$ and $\langle |\nabla h|^2\rangle=\lambda/m$. Differentiating $X$ yields $\langle |\nabla X|^2\rangle=2\lambda/m$ and $\langle |X|^2\rangle=1-1/m$. The Rayleigh quotient after dividing by $c_N\langle|X|^2\rangle$ is $\lambda(3-m)/[(m-1)e^2]$, about **−18.83** for index 8. The initial pattern is a saddle of this frozen energy. An angular perturbation can also perturb the gravitational constraints, and the coupling changes during emission. No growth rate of the coupled system follows from this diagnostic. A constrained angular perturbation analysis is a priority before using the source as a physical mechanism.
