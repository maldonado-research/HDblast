# Bounding a return through a changing bulk

Place a source on a round shell at one instant and ask which points on that shell are causally accessible at a second instant. We allow a curve to travel through a five-dimensional region on the inner side of the shell. The quantity of interest is the **largest angular separation**, understood as a supremum. All angles here are in radians. This is a geometric calculation. It does not assume that a specified field can excite every allowed path.

## One optical coordinate for the moving boundary

Use the [post-input ingoing metric and exact matching](gr.md), setting the AdS length to one. The density and pressure exclude tension. Write
$$
 A=3a(e+p),\qquad B=1+e-H>0,\qquad
 dx=\frac{dt}{a}=\frac{ds}{a_0}=B\,dv .
$$
Here $t$ is shell proper time, $s$ the internal clock, $v$ bulk advanced time. In this calculation $A$ denotes the scaled enthalpy, distinct from the traveling wave amplitude in [the junction](junction.md). Set $x=0$ at emission and $x=\ell$ at reception. A shell light ray covers angle $\ell$. Use the same $x(v)$ throughout the bulk by matching to the shell at that advanced time. For bulk radius $r$ put
$$
 U=1/a,\qquad w=1/r=U+B y .
$$
Retaining smaller radii means $y\ge0$ with both endpoints at zero. Divide the line element by $r^2$. The future causal condition for angular arc element $d\theta$ on the unit three-sphere is
$$
 d\theta^2\le (1+w^2-M w^4)dv^2+2\,dv\,dw,\qquad dv\ge0 .
$$
At $dv=0$ a future radial segment has $dw\ge0$. Substitution gives the exact expression
$$
 \boxed{d\theta^2\le (1+2Ay+Qy^2)dx^2+2\,dx\,dy,\qquad
 Q=1-M(6U^2+4UB y+B^2y^2).}
$$
Indeed $U_x=-H$, the constant coefficient is one by the constraint, and half the linear coefficient is
$$
 (U-2MU^3+B_x)/B=A
$$
by $\dot B=B\,3(e+p)-a^{-2}+2M/a^4$. All the explicit terms in outgoing power have canceled. The bulk mass and power still affect the shell history and the higher powers of depth.

The speed bound is independent of direction on the sphere. Its integral can be realized along a great circle for a given radial path. All upper bounds here are well below $\pi$, so maximum angular length and maximum shortest separation agree as suprema. We allow piecewise smooth causal curves, including inward radial segments at constant $v$ and changes of direction. Curves visiting the reflected copy can be folded onto the first at $y=0$.

## Domain of the comparison

Adopt the Vaidya region for the duration of each flight. The lower construction only needs $0\le y\le.01$. For the upper bound take all smaller regular radii in this model, or restrict the experiment to paths in the specified region. The [window checks](reach.py) give
$$
 0<A<.034,\quad 9.4<M<9.5,\quad 4.56<a<4.65,\quad 1<B<1.03 .
$$
Thus $Q<0$ throughout the inward extension since $6M>a^2$, and $-2<Q<0$ up to $y=.01$. Also $1/r<.24$ on this strip so $f/r^2>0$ there. No horizon model is needed for the constructed paths. A path returning in the Vaidya extension cannot go arbitrarily deep. With $a_*=\sup A$ or a valid positive upper bound, causality gives
$$
 dy\ge-(1+2a_*y)dx/2.
$$
Integrate backward from the endpoint to see that $y\le (e^{a_*\ell}-1)/(2a_*)<.061$ for $\ell<.12$. Positive jumps in depth on radial segments respect this bound. A collar to depth .062 therefore suffices if all excursions must reenter through it with no reversal of advanced time. Alternative bulk geometries, additional boundaries and other paths beyond the collar have no such guarantee.

## A bound that uses the variation of enthalpy during flight

Let $A_-(x)\le A(x)\le A_+(x)\le a_*$ be positive, possibly piecewise constant. Define
$$
 Y=\frac{a_* \ell^2}{8(1-2a_*\ell)},\qquad
 C_-=A_- -Y,\quad C_+=A_+ .
$$
We require $0<Y<\min(.01,\inf A_-)$, verified on each window. For $C=C_-$ or $C_+$ define
$$
 F(x)=\int_0^x C(q)dq,\qquad p(x)=e^{F(x)},\qquad
 \mathcal L(C)=\sqrt{\left(\int_0^\ell p\,dx\right)
                          \left(\int_0^\ell p^{-1}\,dx\right)} .
$$
Here $p(x)$ is an integration weight. Then the reachable angular separation $\Theta$ satisfies
$$
 \boxed{\mathcal L(C_-)\le \Theta\le\mathcal L(C_+).}
$$

**Upper bound.** Where $dx>0$ put $b=d\theta/dx$. The optical inequality with $Q\le0$ gives $d(py)\ge p(b^2-1)\,dx/2$ for $C_+$. It also holds at $dx=0$ where $d\theta=0$ and $d(py)\ge0$. Integrating over the path with both depths zero gives $\int p b^2dx\le\int p\,dx$. Apply Cauchy–Schwarz to $\int b\,dx$ with weights $p,p^{-1}$.

**Lower bound.** Use $C_-$ and set
$$
 c^2=\frac{\int p\,dx}{\int p^{-1}\,dx},\quad b=c/p,\quad c>0,\qquad
 (py)'=\tfrac12 p(b^2-1),\quad y(0)=0 .
$$
This choice gives $y(\ell)=0$, angular length $\mathcal L(C_-)$, and
$$
 y(x)=\frac{\displaystyle\int_0^x du\int_x^\ell dv'\,
                   \sinh\!\left(F(v')-F(u)\right)}
               {\displaystyle p(x)\int_0^\ell p^{-1}\,dx}.
$$
The formula follows by inserting $c^2$ in the integrated equation and canceling the square $[0,x]^2$. The dummy variable $v'$ is angular time. Positivity of $C_-$ makes the interior depth positive. Use $\sinh(F(v')-F(u))\le a_*(v'-u)e^{a_*\ell}$, the rectangle integral of $v'-u$ equal to $\ell x(\ell-x)/2$, and the denominator at least $\ell e^{-a_*\ell}$. Hence $y\le a_*\ell^2 e^{2a_*\ell}/8\le Y$. Throughout that strip
$$
 2Ay+Qy^2\ \ge\ 2(A_- -Y)y .
$$
The constructed path is therefore causal in the original metric and returns strictly from the retained side.

**Direct interpretation.** The product in $\mathcal L^2$ is the double integral of $\cosh(F(x)-F(z))$. Increasing a nonnegative $C$ pointwise increases this product. For constant $C$ the length is $2\sinh(C\ell/2)/C$. In particular, on a short window with continuous positive $A$, the exact leading gain is $A(0)^2\ell^3/24$. The companion [local calculation](local.md) gives the advance in proper time for a comoving receiver and derives the next term under additional smoothness.

## Rational calculation of the excess angle

Write $J=\Theta-\ell$. For either comparison coefficient compute
$$
 V(C)=\ell\int F^2dx-\left(\int Fdx\right)^2.
$$
This is the integral of $(F(x)-F(z))^2/2$ over the square. Terms after the quadratic in the cosh series have successive ratios at most $h=(a_*\ell)^2/12$ starting from the quadratic. Thus
$$
 V(C)\le\mathcal L(C)^2-\ell^2\le V(C)/(1-h).
$$
Rationalizing the difference of square roots, using monotonicity and $\sqrt{\ell^2+V}\le\ell+V/(2\ell)$, gives
$$
 \frac{V(C_-)}{2\ell+V(C_-)/(2\ell)}\ \le J\le\
 \frac{V(C_+)}{2\ell(1-h)} .
$$
The [code](reach.py) integrates the piecewise linear primitive and its square exactly as fractions, using five successive coefficient enclosures for a long window. Its endpoint calculations never subtract two nearly equal floating-point angles.

As a check, intersect these bounds with the [constant comparisons](upper.md) using $\kappa=10$ and $Q\le1$. For the constant upper comparison we can also exploit $Q\le0$. Set $C=a_*$ in $\mathcal L$ and use the series of $\sinh$ starting with the cubic. Successive ratios are at most $a_*^2\ell^2/80$, which gives the additional upper bound $a_*^2\ell^3/[24(1-a_*^2\ell^2/80)]$. Every intersection is nonempty. The [numerical shots](rays.md) check the short-distance behavior with a separate geodesic calculation on reduced backgrounds.
