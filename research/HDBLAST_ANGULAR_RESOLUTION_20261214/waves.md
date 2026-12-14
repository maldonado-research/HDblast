# Tensor waves on an evolving shell

For each angular degree $\ell\ge2$ we compute the retarded response to a prescribed, weak transverse traceless stress. Both signs of the angular curl see the same radial equation. A spherical pulse by itself supplies no linear tensor stress. We use the [ingoing Vaidya–AdS matching](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md) and the [tensor equation and junction conventions](../HDBLAST_TENSOR_ECHO_20261212/equations.md). For a related characteristic treatment of cosmological branes see [Seahra](https://arxiv.org/abs/hep-th/0602194).

## Geometry of the numerical domain

Measure conformal time from the imposed pulse at channel clock $s=3.4$. On the shell, with proper time $\tau$ reset there, contact radius $a_0$ and shell radius $a$,

$$
 dx=\frac{d\tau}{a}=\frac{ds}{a_0}=B\,dv,\qquad
 B=1+e-H,\qquad H=\frac{1}{a}\frac{da}{d\tau}.
$$

Here $v$ is advanced time and $e$ is matter density in tension units. Use $x$ to label the ingoing null surface through each shell event. Label each outgoing radial null surface by the shell clock $z$ at which it lands. Thus the shell is $x=z$, and we need the triangle $0\le x\le z\le L$ with $L=5/47$. We assume two identical reflected interiors, a regular ingoing metric throughout this triangle, no incoming tensor disturbance and quiet data at $x=0$. No central boundary data are needed on the regular triangle. This domain extends deeper into the interior than the shallow rays in the [first-signal calculation](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md).

The two-dimensional metric is $-f\,dv^2+2\,dv\,dr$ with $f=1+r^2-M(x)/r^2$. Along a constant $z$ ray define $P=-2r_z$. Null propagation and its derivative with respect to the outgoing label give

$$
 r_x=\frac{f}{2B},\qquad P_x=\frac{r+M/r^3}{B}P,\qquad
 r(z,z)=a(z),\qquad P(z,z)=a(z)^2B(z).
$$

Indeed $r_x+r_z=da/dx=a^2H$ on the shell and the mass constraint gives $f(v,a)=a^2B(1+e+H)$. Substitution yields the base metric $-\Omega^2 dx\,dz$ with $\Omega^2=P/B$. On the shell $\Omega=a$, and the unit normal into the retained copy is $n=(-\partial_x+\partial_z)/a$.

[background.py](background.py) continues the [reduced channel calculation](../HDBLAST_FINITE_CHANNEL_20261213/line.py) through $s=3.91$ with round trip 2, initial impedance 1 and descent parameter 0.08. The first return interval uses the stored incident history. Its local clock is $s-2=1.4+a_0x$. The code samples $a,B,M$ at half steps, reconstructs $M=a^4[H^2+a^{-2}-e(2+e)]$ and compares it with the integrated mass. It also checks the reconstructed density against the integrated energy. These are numerical checks on reduced solutions. The evolution assumes the exact constraint in the continuum. [characteristic.cpp](characteristic.cpp) integrates each radial column backwards from $x=z$ by classical fourth-order Runge–Kutta. It checks $3.6<r<4.7$ and $P>0$ at the stepped points.

## Field and boundary drive

Write $H_T$ for one metric harmonic coefficient, $\Pi$ for its mixed angular stress and $\lambda_\ell=\ell(\ell+2)$. With zero bulk tensor source and unit AdS length, $\psi=r^{3/2}H_T$ satisfies

$$
 \psi_{xz}=-F\psi,\qquad
 F=\frac{\Omega^2}{4}
 \left[\frac{15}{4}+\frac{\lambda_\ell+3/4}{r^2}+
 \frac{9M}{4r^4}\right].
$$

This follows from the reduced wave equation because $\Box_2=-4\Omega^{-2}\partial_x\partial_z$. Write $w(x)=\psi(x,x)$. The reflected junction $n H_T=-3\Pi$ and $nr=-a(1+e)$ give

$$
 \psi_z-\psi_x=-S-cw,\qquad
 S=3a^{5/2}\Pi,\qquad c=\tfrac32 a(1+e).
$$

The term $cw$ is required by the radial rescaling. Since $\psi(0,z)=0$, integration along the two characteristic directions gives the causal system

$$
 \begin{aligned}
 \psi_z(x,z)&=-\int_0^x F(v,z)\psi(v,z)\,dv,\\
 w'(x)&=S(x)+c(x)w(x)+2\psi_z(x,x),\qquad w(0)=0,\\
 \psi(x,z)&=w(x)+\int_x^z\psi_z(x,q)\,dq .
 \end{aligned}
$$

Here $v$ inside the integral is a dummy conformal coordinate. The output on the shell is $H_T=w/a^{3/2}$.

[waves.py](waves.py) factors out the [angular coefficients](angular.md) and evolves two drives per degree. The remaining stress profiles are $W(\tau)(\tau/a)^m/m!$ for $m=6,7$ with the instantaneous radius at emission. They vanish for $\tau<0$. The common taper $W$ equals one through $\tau=0.04$ and zero from $\tau=0.08$. In between, putting $u=2\tau/0.08-1$, it is

$$
 W=(1-u)^6(1+6u+21u^2+56u^3+126u^4+252u^5).
$$

These powers include the physical spatial derivative factors and the conversion of a proper point to a unit-sphere point. The normal derivative drive uses the local stress without a further factor of shell volume. A finite angular reconstruction changes the spatial support of the excitation.

## Rectangle and triangle updates

Let $h=L/J$ for $J$ time steps, with $x_i=ih$, $z_j=jh$ and $\psi_{ij}$ the field at their intersection. Define $Q_{ij}$ as the integral of $F\psi$ over $[x_{i-1},x_i]\times[z_{j-1},z_j]$ for $1\le i<j$. In each new column $j$ integrate first through these rectangles,

$$
 \psi_{ij}=\psi_{i-1,j}+\psi_{i,j-1}-\psi_{i-1,j-1}-Q_{ij}.
$$

Then let $T_j$ be the integral of $F\psi$ over the triangle $x_{j-1}\le x\le z\le z_j$ and $B_j$ the integral of $S+cw$ along its diagonal in $dx$. Integrating the boundary equation gives

$$
 w_j=2\psi_{j-1,j}-w_{j-1}+B_j-2T_j .
$$

In fact the integral of $\psi_z(x,x)$ over that step is $\psi_{j-1,j}-w_{j-1}-T_j$, by splitting the inner integral at $x_{j-1}$.

Approximate $Q_{ij}$ by $h^2/4$ times the four corner values of $F\psi$, $T_j$ by $h^2/6$ times the three vertex values, and $B_j$ by the endpoint trapezoid. The two scalar denominators for the new values are

$$
 1+\tfrac14 h^2 F_{ij},\qquad
 1-\tfrac12 h c_j+\tfrac13 h^2 F_{jj}.
$$

The code checks the diagonal denominator. The rectangle denominator is positive for the stated geometry. To see the connection with the running sum in the code, let $\delta_i=\psi_{ij}-\psi_{i,j-1}$ and $R_i=h^2[(F\psi)_{i,j-1}+(F\psi)_{ij}]/4$. Then $\delta_i+R_i=\delta_{i-1}-R_{i-1}$. The incoming sum is zero at $i=1$. Subtract it from $2\delta_i$ to get the outgoing sum $\delta_i-R_i$. This avoids retaining all prior columns.

## Convergence at fixed degree

Assume bounded coefficients, regular radial columns, a compatible quiet onset, and bounded second derivatives of $F\psi$ and $S+cw$ on their respective domains. Assume exact arithmetic and exact coefficient samples or uniformly $O(h^2)$ errors in them. Smooth radial data give fourth-order accuracy for the radial Runge–Kutta step. The area formulas integrate linear functions exactly, giving $O(h^4)$ local errors in $Q_{ij}$ and $T_j$. The diagonal quadrature has $O(h^3)$ local error.

To control accumulation, sum the identities before estimating errors,

$$
 \begin{aligned}
 \psi_{ij}&=w_i-\sum_{k=i+1}^j\sum_{m=1}^i Q_{mk},\\
 w_i&=\sum_{k=1}^i B_k-2\sum_{k=1}^i\left(T_k+\sum_{m=1}^{k-1}Q_{mk}\right).
 \end{aligned}
$$

The sums contain $O(J^2)$ area terms and $O(J)$ boundary terms, for total consistency error at most $C h^2$ including the stated coefficient errors. Let $A_j$ be the maximum absolute field error in column $j$. For each column strip $k$ the combined area weights in these expressions are at most $2Lh$. All quadrature weights are nonnegative. With $K=\|c\|_\infty/2+2L\|F\|_\infty$ using bounds covering the numerical coefficients, one obtains

$$
 A_j\le C h^2+Kh\sum_{k=1}^j(A_{k-1}+A_k),\qquad A_0=0.
$$

For $Kh<1$, isolating $A_j$ and iterating gives

$$
 A_j\le\frac{C h^2}{1-Kh}
 \left(\frac{1+Kh}{1-Kh}\right)^{j-1}.
$$

This proves second-order convergence for fixed $\ell$ and $L$ as $h\to0$. The bound can be extremely conservative because $F$ grows quadratically in $\ell$. It gives no uniform accuracy claim as the angular cutoff increases. In the [replay](replay.py) the time grids subsample a common numerical background. Refinement tests isolate the wave stepping error to the extent permitted by background accuracy and floating-point cancellation. They cannot establish convergence of that background, a point-source limit or a precise ratio when one component is nearly zero.

## An independent control with a known boundary trace

In flat mode set $F=m^2/4$. With $t=(x+z)/2$ and $y=(z-x)/2\ge0$, the field solves $\psi_{tt}-\psi_{yy}+m^2\psi=0$. At $y=0$ prescribe $-\psi_y=g(t)$ and use quiet initial data. The decaying Laplace solution has boundary transform $\widehat g(p)/\sqrt{p^2+m^2}$. Its inverse gives

$$
 w_{\rm ref}(t)=\int_0^t J_0(m(t-v))g(v)\,dv .
$$

The control uses $L=0.29$, $g(t)=(t/L)^3$, $m=0,9,57$ and direct Bessel quadrature. It sets $c(t)=1+0.3\sin(8t)$ and $S(t)=g(t)-c(t)w_{\rm ref}(t)$ so the same exact solution exercises the implicit boundary update. On $J=80,160,320,640$ the test requires the maximum absolute error over all sampled times and masses to shrink by a factor between 3.85 and 4.15 at each doubling. The control checks the wave and boundary updates separately from the curved geometry reconstruction.
