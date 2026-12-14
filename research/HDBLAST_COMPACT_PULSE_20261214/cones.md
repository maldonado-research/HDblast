# What is the earliest possible arrival from a compact source?

The first test of the simulation is a region where the **continuum field must vanish**. The source can act at any point in a cap, so the relevant distance starts at the cap edge. We first derive the domain of dependence, then give upper and lower bounds that use the shell history without requiring a ray search.

Assume quiet initial data, a local retarded boundary law, no independent incoming disturbance and the [matched ingoing geometry](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md) throughout the domain under consideration. The same conditions apply to both reflected interiors. The two [angular differential operators](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md) preserve support. The bounds concern **possible** propagation. A physical source can vanish at its edge, a polarization can cancel, and an instrument can respond later.

## 1. The angular speed inside the null triangle

Use the [optical coordinates](../HDBLAST_ECHO_GEOMETRY_20261213/optimum.md) with shell conformal clock $x$, inward depth $y$, radius $r$ and unit three-sphere metric $d\Omega_3^2$. Write $U_0=1/a$, $1/r=U_0+By$ and

$$
 r^{-2}ds^2=-G\,dx^2-2\,dx\,dy+d\Omega_3^2,\qquad
 G=1+2A y+Q y^2,\qquad Q=1-M(6U_0^2+4U_0By+B^2 y^2).
$$

Here $A=3a(e+p)$ in the shell stress convention. On a flight of conformal duration $L$ use the background bounds

$$
 0<L\le .12,\quad 0<A\le b\le .034,\quad
 4.56<a<4.65,\quad 1<B<1.03,\quad 9.4<M<9.5 .
$$

For the numerical experiment $L\le T=5/47$. The following estimates require these inequalities on the selected interval. They do not certify the computation of the background itself.

Label outgoing radial null surfaces by their shell landing clock $z$. For $0\le x\le z\le L$ let $y=y(x,z)$ with $y_x=-G/2$ and $y(z,z)=0$. Differentiation along the diagonal gives $2y_z(z,z)=1$. Put $D=G_y/2$ and

$$
 J=2y_z=\exp\!\left(\int_x^z D(v,y(v,z))\,dv\right)>0,
 \qquad r^{-2}ds^2=-J\,dx\,dz+d\Omega_3^2 .
$$

Thus $J=\Omega^2/r^2$ in the [wave calculation](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md). Both null labels are nondecreasing along future causal paths. In $t=(x+z)/2$ and $R=(z-x)/2$ the angular arclength $\theta$ satisfies

$$
 (d\theta/dt)^2\le J\left[1-(dR/dt)^2\right].
$$

A useful uniform bound comes from depth concavity. At fixed $z$ set $d=z-x$. Since $Q<0$ we have $0\le y$ and $dy/dd=G/2\le 1/2+by$. Hence

$$
 y\le\frac{e^{bd}-1}{2b}<.061 .
$$

On this whole depth interval $Q>-2.4$, so $G>.991$ and $y\ge .495d$. Also

$$
 D_y=1-6M(U_0+By)^2=-k<-1.6,\qquad D(x,0)=A(x).
$$

Consequently $D(x,y(x,z))\le b-.792(z-x)$. Integration gives

$$
 \log J\le bd-.396d^2\le b^2/1.584,\qquad \sqrt J<1.000366 .
$$

This bounds local angular speed. A wave using the faster interior region must also travel into it and back. Its maximum shell-to-shell reach obeys a much tighter estimate.

## 2. Exact factorization of the maximum reach

Let $\Theta(L)$ be the largest angular separation reachable between shell events at clocks $0$ and $L$. For any positive continuous $p(x),q(z)$ such that $J(x,z)\le p(x)q(z)$ on the triangle,

$$
 d\theta\le\sqrt{J\,dx\,dz}\le\tfrac12[p(x)\,dx+q(z)\,dz] .
$$

The inequality includes segments at constant $x$ or constant $z$. Integration bounds the reach by a sum of two one-dimensional integrals. In fact

$$
 \boxed{\displaystyle
 \Theta(L)=\min_{pq\ge J}\frac12
 \left(\int_0^L p(x)\,dx+\int_0^L q(z)\,dz\right).}
$$

To see sharpness, take the [maximizing interior ray](../HDBLAST_ECHO_GEOMETRY_20261213/optimum.md) with depth $Y$, angular velocity $h>0$ and

$$
 Y'=(h^2-G(x,Y))/2,\qquad h'/h=-D(x,Y).
$$

Write $Y(x)=y(x,Z(x))$. Such a $Z$ exists because $y(x,x)=0$, $y_z>0$ and $Y(x)\le y(x,L)$. For the last comparison, integrate backwards from $Y(L)=y(L,L)=0$. The backwards depth rate for $Y$ is smaller by $h^2/2$ at equal depth. The ray has $Z(0)=0$, $Z(L)=L$ and $Z'=h^2/J(x,Z)>0$.

Set $p(x)=h(x)$ and define $q$ by $q(Z(x))=J(x,Z(x))/h(x)$. At fixed $z$,

$$
 \partial_x\log\frac{J(x,z)}{p(x)q(z)}
 = D(x,Y(x))-D(x,y(x,z)).
$$

Since $D$ decreases with depth, this derivative is positive for $x<Z^{-1}(z)$ and negative for $x>Z^{-1}(z)$ in the allowed interval. The ratio has maximum one on the ray. Also $q(Z)Z'=h=p$, so integration gives equality. This establishes the factorization even when $A,B,M$ vary with time.

Equivalently, the null clocks $u=\int_0^x p$ and $v=\int_0^z q$ make the angular speed at most one with respect to $(u+v)/2$. Along the optimal ray $u=v$ and the speed is exactly one. The shell in these coordinates generally moves. This change of clock is an analytic construction for this endpoint pair.

## 3. A two-sided estimate using only the history of A

Define

$$
 I(x)=\int_0^x A(v)\,dv,\qquad
 P=\int_0^L e^{-I(x)}dx,\qquad S=\int_0^L e^{I(z)}dz,\qquad U=\sqrt{PS}.
$$

Because $D\le A$, the product $e^{-I(x)}e^{I(z)}$ majorizes $J$. Take $p=\sqrt{S/P}\,e^{-I}$ and $q=\sqrt{P/S}\,e^{I}$. Their integrals are equal and give $\Theta\le U$. The same upper bound follows directly from $G\le1+2Ay$. For $dx>0$,

$$
 d\theta\le\frac12(p+G/p)dx+dy/p
 \le\frac12(p+1/p)dx+d(y/p).
$$

The last step uses $p'/p=-A$. The depth term vanishes between shell endpoints, including paths with radial segments or intermediate returns.

**How close is this upper bound?** For a trial path $z=Z_0(x)$, match the cumulative integrals of the two weights,

$$
 \frac{1}{S}\int_0^{Z_0(x)}e^{I(v)}dv
 =\frac{1}{P}\int_0^x e^{-I(u)}du.
$$

This defines a strictly increasing map with endpoints $0,L$. Subtracting the cumulative integral up to $x$ gives

$$
 \int_x^{Z_0(x)}e^{I(v)}dv
 =\frac1P\int_0^x\int_x^L 2\sinh(I(v)-I(u))\,dv\,du.
$$

The right side is nonnegative. Using $P\ge L e^{-bL}$, $e^I\ge1$ and $\sinh(I(v)-I(u))\le b(v-u)\cosh(bL)$ gives

$$
 0\le d(x)=Z_0(x)-x\le e^{bL}\cosh(bL)\,b\,x(L-x)<.000124 .
$$

Along each column from $x$ to $Z_0(x)$ the depth satisfies $y(v,Z_0(x))\le e^{bL}(Z_0(x)-v)/2<.000063$. There $k<1.8$, hence $D\ge A-1.8y$. Integrating the log of the metric factor gives

$$
 \log\frac{J(x,Z_0(x))}{p(x)q(Z_0(x))}
 \ge -\frac{1.8}{4} e^{bL}d(x)^2 .
$$

The trial path can follow a great circle at angular rate $\sqrt{J(x,Z_0)Z_0'}$. Since $q(Z_0)Z_0'=p$, this rate is at least $p(x)[1-1.8 e^{bL}d(x)^2/8]$ by $e^{-s}\ge1-s$. Integrate and use $p/U=e^{-I}/P\le e^{bL}/L$ and $\int_0^L x^2(L-x)^2dx=L^5/30$ to obtain

$$
 \boxed{0\le U-\Theta(L)\le
 U\,\frac{1.8}{240}e^{4bL}\cosh^2(bL)\,b^2 L^4.}
$$

Thus a pair of one-dimensional integrals gives an upper estimate with an explicit fifth-order absolute error. The lower estimate uses a trial null curve within the stated regular region. It bounds geometric reach, regardless of the amplitude carried by any particular solution.

## 4. Interval bounds and first arrival from a cap

For nonnegative envelopes $A_-\le A\le A_+\le b$, the corresponding $U$ values satisfy $U_-\le U\le U_+$. Indeed,

$$
 U^2=\int_0^L\int_0^L\cosh(I(v)-I(u))\,du\,dv .
$$

Increasing $A$ pointwise increases the absolute integral between every pair of times. In particular the constant upper envelope $b$ gives

$$
 U\le U_b(L)=2\sinh(bL/2)/b\le L+.042 b^2L^3<1.000001 L
$$

by the [small-argument bound](../HDBLAST_FIRST_SIGNAL_20261214/fixed.md). On $bL\le .00408$ one may round the error coefficient outwards and use

$$
 U_- - .0077 b^2L^5\le\Theta(L)\le U_+ .
$$

The uncertainty due to interval envelopes is separate from the fifth-order gap for an exact history. On a constant panel of value $a_p>0$, width $w$ and left cumulative integral $I_0$, the two increments to $P,S$ are $e^{-I_0}(1-e^{-a_p w})/a_p$ and $e^{I_0}(e^{a_p w}-1)/a_p$. A zero panel contributes $we^{-I_0}$ and $we^{I_0}$.

Suppose the probe acts only inside an angular cap of radius $\rho$ for all times from $0$ onward. At shell clock $L$, a receiver at angle $\alpha$ from the center must be quiet if $\alpha>\rho+U_b(L)$. The angular triangle inequality supplies the cap term. A later emission cannot enlarge this region of possible influence because one could wait at its source point before launching. Any later return of that pulse within the same causal geometry also obeys this bound, including a sequence of reflections. Independent incoming data or an additional propagation law would require a separate domain-of-dependence analysis.

For $s=\alpha-\rho>0$, no causal response is possible strictly before

$$
 L_{\rm lower}=\frac{2}{b}\operatorname{asinh}(bs/2) .
$$

For $b=.034$ and $\rho=.4/47$, the two receivers have the following limits. The lead column rounds upwards and compares with a shell light ray starting at the nearest cap edge.

| Receiver angle | Shell light time $s$ | Upper bound on conformal lead $s-L_{\rm lower}$ |
| --- | ---: | ---: |
| $1/47$ | $3/235$ | $1.003\times10^{-10}$ |
| $5/47$ | $23/235$ | $4.516\times10^{-8}$ |

These are dimensionless conformal times. They indicate how fine a time measurement must be to isolate the early interval. They give no assurance that the signal in that interval is large enough to detect.

## 5. A seventh-order bound from the trial ray

When the exact history is available, the trial path in Section 3 gives a much closer estimate of the optimum than the first bound suggests. Keep $p,q,Z_0,d$ from that section and define

$$
 E(x)=\frac12\log\frac{p(x)q(Z_0(x))}{J(x,Z_0(x))},\qquad
 h_0(x)=\sqrt{J(x,Z_0(x))Z_0'(x)}=p(x)e^{-E(x)},\qquad
 R_0=\int_0^L h_0(x)\,dx .
$$

This is the reach of a specified null path, so $R_0\le\Theta$. We can also bound $\Theta$ from above with a product that equals $J$ on this same path. Let $Y_0(x)=y(x,Z_0(x))$ and choose

$$
 p_1(0)=p(0),\qquad (\log p_1)'=-D(x,Y_0(x)),\qquad
 q_1(Z_0(x))=\frac{J(x,Z_0(x))}{p_1(x)} .
$$

The sign argument in Section 2 uses just the strict increase of $Z_0$ and this derivative of $\log p_1$. Thus $p_1 q_1\ge J$ throughout the triangle. The two terms in the upper estimate need not be equal on the trial path. Measure their imbalance by

$$
 f(x)=\log\frac{p_1(x)}{h_0(x)}
 =\int_0^x[A(v)-D(v,Y_0(v))]\,dv+E(x).
$$

For any real constant $c$, rescaling the pair by $e^{-c},e^c$ leaves its product unchanged. In the second integral of Section 2 substitute $z=Z_0(x)$. Since $q_1(Z_0)Z_0'=h_0^2/p_1$, the resulting estimate is

$$
 R_0\le\Theta(L)\le\int_0^L h_0(x)\cosh(f(x)-c)\,dx .
$$

Write $m=bL$ and $K=1.8$. The previous short-column bounds give

$$
 0\le A-D(x,Y_0)\le K e^m d(x)/2,\qquad
 0\le E(x)\le K e^m d(x)^2/8 .
$$

Using $d(x)\le e^m\cosh(m)b\,x(L-x)$, the integral of $x(L-x)$ is $L^3/6$ and its maximum is $L^2/4$. Therefore

$$
 0\le f(x)\le\Lambda=
 \left[\frac{K}{12}e^{2m}\cosh(m)
 +\frac{K}{128}e^{3m}\cosh^2(m)m\right] bL^3
 <.152\,bL^3<9\times10^{-6}.
$$

Choose $c=\Lambda/2$. Applying $\cosh u-1\le u^2\cosh(u)/2$ and $R_0\le U<1.000001 L$ gives

$$
 \boxed{0\le\Theta(L)-R_0\le R_0[\cosh(\Lambda/2)-1]\le .003\,b^2L^7 .}
$$

The improvement comes from the quadratic cost of the imbalance. Evaluating $R_0$ still requires the metric factor $J$ along the trial curve.

## 6. A seventh-order estimate from shell quantities alone

The same accuracy in powers of $L$ is possible using just the histories of $A$ and the depth curvature on the shell, $k_0(v)=6M(v)/a(v)^2-1$. Define

$$
 B_0(x)=\frac14\int_x^{Z_0(x)}(Z_0(x)-v)k_0(v)\,dv,\qquad
 C=U-\int_0^L p(x) B_0(x)\,dx .
$$

To evaluate $B_0$ one can difference primitives of $k_0(v)$ and $v k_0(v)$ at the two endpoints. The definition requires neither an interior metric solve nor a search over launch directions.

To quantify the error, fix $x$ and write $Z=Z_0(x)$. Since $D_y=-k$ and $2y_z=J$,

$$
 \begin{aligned}
 E(x)&=\tfrac12\int_x^Z [A(v)-D(v,y(v,Z))]\,dv\\
 &=\tfrac14\int_x^Z\int_v^Z k(v,y(v,w))J(v,w)\,dw\,dv .
 \end{aligned}
$$

Replacing the integrand in the second line by $k_0(v)$ gives $B_0(x)$. Throughout this triangle, $\delta=w-v\le d(x)<.000124$. Section 1 gives $y(v,w)\le e^{b\delta}\delta/2\le .501\delta$. The coefficient bounds imply

$$
 |k_y|=12MB(U_0+By)<27,\qquad
 -1.8(.000063)\le D\le .034 .
$$

Hence $|\log J(v,w)|\le .034\delta$, $J(v,w)\le 1.000005$ and $|J(v,w)-1|\le .035\delta$. It follows that

$$
 |k(v,y(v,w))J(v,w)-k_0(v)|
 \le(27\cdot .501\cdot 1.000005+1.8\cdot .035)\delta
 <14\delta
$$

for $\delta>0$, with zero error on the diagonal. Integrating yields $|E-B_0|\le 14d^3/24$. Also $0\le E\le .226d^2$, so $0\le e^{-E}-(1-E)\le E^2/2\le .026d^4$. Finally, $p/U\le e^m/L$ and $\int_0^L x^3(L-x)^3dx=L^7/140$ give

$$
 \begin{aligned}
 |R_0-C|&\le (14/24+.026\cdot .000124)\int_0^L p(x)d(x)^3\,dx\\
 &\le (14/24+.026\cdot .000124)\frac{U e^{4m}\cosh^3(m)}{140}\,b^3 L^6
 \le .0044\,b^3L^7 .
 \end{aligned}
$$

Combining this with Section 5 and $b\le .034$ gives a two-sided shell estimate

$$
 \boxed{|\Theta(L)-C|\le .0032\,b^2 L^7 .}
$$

At $L=5/47$ and $b=.034$ this geometric error is below $5.705\times10^{-13}$ radians. The estimate assumes exact inputs and exact integration. Any error from reconstructing the shell history, inverting the cumulative weights or evaluating the integrals must be accounted for separately. The monotonicity of $U$ in Section 4 alone does not establish monotonicity of $C$.
