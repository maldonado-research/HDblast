# Can splitting the pulse raise the visible yield?

[Study guide](README.md) · [Conversion law](visible.md) · [Interval certificate for the tangent](tangent.md) · [Numerical comparisons](histories.py)

**No, under the following assumptions.** The optimum near 2.26522 for the specified two-state example remains sharp for any nonnegative sequence or distribution of perfectly absorbed radial arrivals into the hidden label. This statement uses a stronger restriction on the bulk than the [total radiation bound](timing.md). Here $P_n=J\ge0$. There is no return to the interior, extraction from the wall or bypass of the hidden label. Reverse reactions **within** the wall remain present.

Use $a_0=2$, $a_f=6$, $B=1+V=9/8$, $R_0=0$, $\mu_0=8$, $\mu\ge0$ and the expanding branch. All arriving cohorts are mutually incoherent. Each starts in the pure hidden state, is linear in its own intensity and follows the same conversion dynamics with $(\gamma,\omega,\delta)=(1,4,1)$. Radiation determines the expansion through its full density. There is no bound on peak incident power. Changing these assumptions changes the problem.

## A common clock and a supporting line

Let $N=\log(a/a_0)$, $T=\log(a_f/a_0)$ and $Y=a^4R$. A positive arrival adds $dY\ge0$. Between arrivals the radiation continues to mix. The conformal time remaining after log radius $s$ is
$$
 t(s)=\int_s^T\frac{dN}{aH}.
$$
It depends on the **whole** deposition history. For $\Pi(t)=(1-e^{-2t}\cos4t)/2$, linear superposition of the two-state equations gives the exact final comoving visible energy
$$
 Z=\int_{[0,T]}\Pi(t(s))\,dY(s).
$$
This includes jumps, taking $Y(0^-)=0$. For the single pulse maximizing visible density, let $t_*$ be the remaining time at absorption, $\beta=\Pi'(t_*)$, $\alpha=\Pi(t_*)-\beta t_*$. The [tangent proof](tangent.md) establishes for all $t\ge0$
$$
 \Pi(t)\le\alpha+\beta t,\qquad \alpha>0,\ \beta>0 ,
$$
with equality only at $t_*$. Integrating the bound and exchanging order in the nonnegative double integral gives
$$
 Z\le \alpha Y_f+\beta\int_0^T\frac{Y(N)}{aH}\,dN .
 \tag{1}
$$
The first term values final radiation and the second rewards time available for conversion. Maximizing them separately would generally give an unattainable sum.

## A larger, tractable set of controls

Put $U=B^2-1$, $k=a^{-2}$, $x=H+B+R$, $W=x-B$ and
$$
 q=\frac{W^2-U+k}{2(B+W)},\quad h=W-q,\quad
 F=2(U-W^2)-k .
$$
The [junction equations](timing.md) imply $0\le R\le q$, $h\le H\le W$ and $W_N=F/H$. Perfectly absorbed null jumps keep $W$ continuous. For finite nonnegative measures the following comparison uses the same continuous $W$ equation and the Friedmann constraint almost everywhere, or follows by limits of regular controls. In particular it does not posit a separate metric jump at each injection.

Allow **any** measurable $\theta(N)\in[0,1]$ and define
$$
 v=\frac{1-\theta}{W}+\frac{\theta}{h},\qquad
 W_N=v F,\qquad W(0)=\sqrt{33}/8.
$$
Every original history has $v=1/H$ for some such choice. This larger class drops monotonicity of $Y$ and even allows an independent last deposit up to $a_f^4 q(W_f,T)$. Using $Y/(aH)=a^3(Wv-1)$, an upper bound for (1) is the largest value of
$$
 {\cal L}=\alpha a_f^4 q(W_f,T)+
   \int_0^T \beta a^3(Wv-1)\,dN.
 \tag{2}
$$
Here $q$ is evaluated at the indicated log radius.

All relaxed solutions stay in the strip $\sqrt{U-k}\le W\le\sqrt{33}/8$. At the lower boundary $q=0$, $F=k$ and the derivative agrees with the derivative of the lower boundary. At the upper boundary $F<0$. Throughout the strip $h=(x-(1+k)/x)/2\ge\sqrt{U-k}\ge1/8$. The dynamics and payoff are uniformly Lipschitz in state and affine in control. A maximizer exists. In a maximizing sequence take a uniformly convergent subsequence of the equicontinuous states and a weak-star convergent subsequence of the bounded controls. The interval constraint survives this convergence, and uniform convergence of the coefficients of the controls lets both integrated dynamics and payoff pass to the limit.

## Why a maximizing control switches just once

Write $f=vF$, $L=\beta a^3(Wv-1)$ and introduce the adjoint $\lambda$ by
$$
 \lambda_N=-L_W-\lambda f_W,\qquad
 \lambda(T)=\alpha a_f^4 h_f/x_f>0 .
$$
Subscripts on $L,f,v$ denote partial derivatives with $\theta$ fixed. In particular $q_W=h/x$. For any test control $\tilde\theta$ in the allowed interval, perturb the maximizer toward it by a small positive fraction. Differentiate (2), integrate the state variation by parts using this adjoint, and obtain the necessary inequality
$$
 \int_0^T (\tilde\theta-\theta)(1/h-1/W)
 \underbrace{\big[\beta a^3 W+\lambda F\big]}_{\displaystyle S}\,dN\le0 .
$$
This argument needs no sufficiency assumption about stationary points. The maximum exists and every maximum must satisfy the inequality for arbitrary measurable changes.

The adjoint stays positive by backward integration of its scalar linear equation since $L_W\ge0$. Indeed $Wv=1-\theta+\theta W/h$, and
$$
 h-W h_W=\frac{BW^2+(B+2W)(U-k)}{2x^2}>0 .
$$
Along the trajectory a direct differentiation cancels the terms containing $F_W$ and gives
$$
 S_N+F v_W S=3\beta a^3 W+2k\lambda>0 .
$$
Therefore $S$ times a positive integrating factor increases strictly. Below a possible crossing, the variational inequality forces the smaller $v=1/W$. Above it, the larger $v=1/h$ is forced. Where $h=W$ both choices coincide. This includes an immediate switch or one at the end.

The first leg is free expansion with no radiation. On the second $R=q$ and $\mu=0$, since $H=h$. Direct differentiation gives $q_N=-4q$ there. The transition at the common $W$ is precisely absorption of all remaining mass, followed by free dilution. An endpoint switch also has this interpretation because the terminal reward in (2) includes full absorption. Thus every maximum of the enlarged problem has the value of **one** such pulse. This reduces an arbitrary injection history to a one-variable upper bound without holding its clock fixed.

## Closing the bound

For a single arrival at $b$, the objective in (2) is $G(b)=Y(b)[\alpha+\beta\eta(b)]$, with the functions of the [one-pulse problem](visible.md). At the maximizing radius $b_*$ for $Y\Pi(\eta)$, the tangent makes both the value and first derivative agree with $G$. The [interval proof](tangent.md) verifies this is the unique maximum of $G$. Equation (1) is an equality there. Therefore the bound is sharp, with
$$
 2.26522182557<b_*<2.26522182559,\qquad
 0.001074636593724281\le Z_{\max}/6^4\le0.001074636593724282.
$$
For smooth bounded states with pulse widths tending to zero, the integrated clock across the pulse vanishes because $H\ge1/8$. The mass-drop construction in the [timing note](timing.md) thus approaches the same yield. Equality in (1) requires all deposits to see the same remaining time. That time decreases strictly with $N$, so positive deposits at distinct radii cannot attain it. This gives no uniform gap for pulses arbitrarily close together.

## Analytic check of the last optimization

Use $s=\log(b/a_0)$ for a single arrival. Just before it write $u=\mu_0/b^4$, $k=b^{-2}$, $W=\sqrt{U-k+u}$, $x=B+W$, $Y=\mu_0/(2x)$ and $h=W-u/(2x)$. On the post-pulse leg $R=Y/a^4$, $H^2=U-a^{-2}+2BR+R^2$. Differentiating $G$ under the integral gives
$$
 G_s=Y_s(\alpha+\beta K)-\frac{\beta Y}{b h},
 \qquad K=\int_s^T\frac{U-a^{-2}+BR}{a H^3}\,dN .
$$
For $b\ge4$, $Y_s\le0$, so $G_s<0$. Before 4, $Y_s>0$ and $K$ decreases. Indeed, with $d=U-a^{-2}>0$, the derivative of $(d+BR)/H^3$ in $R$ has numerator $-(2B+3R)d-B^2R-2BR^2$ over $H^5$. The lower limit also increases.

On this earlier interval $G_s$ has the sign of $D(\alpha/\beta+K)-1$, where
$$
 D=\frac{b(2u-k)(1-\xi)}{x},\qquad \xi=\frac{u}{2Wx}.
$$
Here $2u-k<2W^2$, $W<B$ and $0<\xi<W/(2x)<1/4$. Since $W_s=-(2u-k)/W$, $\xi_s\ge-4\xi$ and $-x_s/x<1$. Also $(\log[b(2u-k)])_s<-3$. Thus $(\log D)_s<-3+1+4\xi/(1-\xi)<0$. The sign can cross zero only once, and tangency supplies that zero.

## What would invalidate the comparison?

Coherent interference between arrivals, history-dependent rates, nonlinear occupations, massive species, selective escape and momentum exchange with different pressures can all violate steps in this proof. A different positive response function with no global supporting line at its optimum would also require a new analysis. The result is a test of the assumed transport law. It does not describe formation of a thermal spectrum.

## Numerical check of the time accounting

Run **python3 -I -B histories.py**. The test spends four equal shares of the starting mass at nine allowed radii, permitting coincident pulses. Each segment uses its updated mass and accumulated radiation. The code evolves the two-state system between deposits and compares with superposition using each cohort's remaining time. Of 495 histories, the best places all four shares together near 2.26522. The best of the 486 histories with distinct times on this grid gives approximately 0.001074155. Changing each quadrature from 128 to 256 panels moved the outputs by less than $2\times10^{-14}$. The grid is a numerical check. Its floating-point peak should not be used to locate the narrow interval certified by integer arithmetic.
