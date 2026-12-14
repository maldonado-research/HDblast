# Put both receivers in the same places in every model

A fixed-clock comparison asks which angular position a leading wave can reach by a given time. An experiment can instead fix the positions and wait. Here we prove bounds for the latter design **without** solving the ray again.

Use the [geometry notation](geometry.md). Put receivers on the same great circle at $\alpha=1/47$ and $5/47$ radians. These equal $\Delta s/4.7$ for $\Delta s=0.1$ and $0.5$. The archived nominal interval has length $\ell=\Delta s/a_0\ge\alpha$. The first arrival at angle $\alpha$ occurs at an unknown conformal flight time $L<\alpha$. Indeed the optimum reach $\Theta(L)$ starts at zero, grows at least by the extra time by concatenating with a shell path, and strictly beats the shell. Continuity follows locally from the nonzero return derivative $Y_\lambda$ and continuous dependence of the ray on its endpoints. All shorter intervals inherit the window inequalities.

## A bound on the time advantage

Write $a_*= \min_{\rm bound} A>0$ and $b_*=\max_{\rm bound} A$ for the lower and upper numbers from the entire nominal window. These are bounds on the linear optical coefficient, distinct from the radius and the tangential fraction. We obtain
$$
 0.041\,a_*^2 L^3\ \le\ \Theta(L)-L\ \le\ 0.042\, b_*^2 L^3 .
$$

**Upper estimate.** Apply Cauchy–Schwarz with weights $e^{\pm b_*x}$ to the maximizing ray. Since $G\le1+2b_*Y$, its depth terms integrate to endpoint values that vanish,
$$
 \Theta^2\le
 \int_0^L e^{-b_*x}dx\int_0^L e^{b_*x}(G+2Y')dx
 \le \left(\frac{2\sinh(b_* L/2)}{b_*}\right)^2 .
$$
Divide by $L$ and expand the hyperbolic sine. After the first correction $b_*^2L^2/24$, successive coefficients including their powers have ratio at most $(b_*L)^2/80$. Here $b_*L<.00408$.

**Lower estimate.** Try the interior parabola $Y=a_*x(L-x)/2$ and put $q=a_*L$. This depth is below $.000062$ throughout and in the allowed strip. The squared angular speed can reach at least $1+z$ with $z=2Y'+2a_*Y-2Y^2$. Since $0\le Y\le a_*L^2/8$,
$$
 |z|\le q+q^2/4<.005,\quad
 \langle z\rangle=q^2/6-q^2 L^2/60,\quad
 \langle z^2\rangle\le q^2/3+q^4/16.
$$
The cross term integrates to zero. Taylor's inequality $\sqrt{1+z}\ge1+z/2-.126z^2$ holds here since $1/[8(.995)^{3/2}]<.126$. Substitution with $L<.12$ and $q<.00408$ gives the lower estimate. This proof bounds the causal front of the metric.

Set $\Theta(L)=\alpha$. With $L_-=\alpha-.042 b_*^2\alpha^3$, the conformal lead $\alpha-L$ is in $[.041 a_*^2 L_-^3,.042 b_*^2\alpha^3]$. Multiply by the interval of $a$ to bound the receiver's **proper** lead $\int_L^\alpha a\,dx$ over a shell-confined light ray. In the table the lead is multiplied by $10^9$ in AdS units. No conversion to seconds is assumed.

## How much can the launch direction move?

For the shorter flight the weighted moment is
$$
 W(L)=\int_0^L (1-x/L)A(x)\,dx,\qquad
 0<W'(L)=\int_0^L x A(x)\,dx/L^2\le b_*/2 .
$$
Thus its change from the nominal moment $W(\ell)$ lies between $-b_*(\ell-L_-)/2$ and zero. In the [logarithmic launch estimate](geometry.md) all the bounds on the depth and remainder can still use the larger $\ell$. Subtracting that interval of possible loss from the nominal logarithmic enclosure, **before** intersecting with any fixed-clock direction, encloses the launch at the fixed receiver. Apply the same bounds on $\tanh\lambda$ and $\sqrt{1-\mu_e^2}$ as before. The paired ratio uses angles $5/47$ and $1/47$ at the same start in the same solution.

At $s=3.4$ the near receiver leads the shell light cone by just $0.21$ to $1.49$ billionths of a unit of proper time across the five families. If a test needs a full acquisition window **after** the central bulk arrival and **before** the shell light front, its duration must fit inside that lead. A finite source and clock uncertainty further reduce the usable window. Resolving the leading polarization ratio at that scale is a separate problem.
