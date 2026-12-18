# Why the fastest admissible source wins here

[Overview](README.md) · [Geometry](source.md) · [Arithmetic checks](certificate.py)

For the radius $e=9/5$ and initial data in the source note, **full power almost everywhere along the active interval uniquely maximizes final total radiation**. This result permits arbitrarily many pauses. It imposes the power bound in the emitter geometry and includes the effect of every emission on the receiver's clock. The proof below uses the particular numerical margins of this example.

## State variables and uniform bounds

Let $0\le s=1/2-1/a\le S_f=1/3$, $z=1/a$, $\sigma=B+Yz^4$, $B=9/8$, $H=\sqrt{\sigma^2-1-z^2+\mu z^4}$, $x=\sigma+H$ and $W=x-B$. Write $\mathcal P=\alpha L(\mu)$ with measurable $0\le\alpha\le1$. The change of clock is strictly increasing. Thus a choice of the control along $s$ defines an emission schedule in $u$ and conversely, up to the last light signal reaching the receiver at $a=6$. Define
$$
 \xi=\int_\mu^8\frac{dm}{L(m)},\qquad
 C=\frac1{xH},\qquad w=\frac1{2x}.
$$
The two-state gravitational evolution, with primes denoting $d/ds$, is
$$
 \xi'=\alpha C,\qquad Y'=\alpha C L w,\qquad \xi(0)=Y(0)=0 .
 \tag{1}
$$
Here $d\mu/d\xi=-L$. The target is $Y(S_f)$.

The expansion floor $H\ge1/8$ follows from nonnegative $Y,\mu$. The source inequality in the geometry note prevents any finite-$u$ exhaustion. The floor and $x\ge B$ ensure finite $u$. To obtain stronger bounds, put $U=B^2-1$. Direct differentiation of the constraint with $d\mu=-2x\,dY$ gives
$$
 W'=\frac{F}{zH},\qquad F=2(U-W^2)-z^2,\qquad
 F'+\frac{4W}{zH}F=2z.
$$
Consequently $W\le W_0=\sqrt{33}/8<.719$ by the upper barrier, and $w$ changes from increasing to decreasing at most once. The mass balance and $Y'\ge0$ give
$$
 \mu+2BY\ge\mu+\frac{B}{B+.719}(8-\mu)\ge\frac{8B}{B+.719}.
$$
Completing the square in $z^2$ gives
$$
 H^2\ge U-z^2+\frac{8B}{B+.719}z^4
 \ge U-\frac{B+.719}{32B}>.457^2 .
$$
In particular $1.582<x<1.844$, $.271<w<.317$, and the total variation of $w$ is less than $.092$. These bounds apply to every allowed control.

For $0\le\mu\le8$ the power cap satisfies $L<13$. On $2\le\mu\le8$ it also satisfies $L>7$. The [arithmetic check](certificate.py) divides the mass interval into bins of width $1/16$. On $[l,r]$ use $lK(r)\le L(\mu)\le rK(l)$ with $K=L/\mu$ decreasing, using the continuous value at zero. Thus
$$
 \mu\ge8-\frac{13}{3(1.582)(.457)}>2 .
$$
All solutions remain in a compact region of smooth coefficients. These estimates also justify differentiating solutions of (1) along a line of controls.

## A small change of schedule

Write $\lambda_\xi,\lambda_Y$ for the two adjoint components, with terminal values $0,1$. Their equation is minus the transpose of the state derivative of (1) acting on the adjoint. Set
$$
 S=\lambda_\xi+Lw\lambda_Y .
$$
A bounded admissible perturbation $\delta\alpha$ gives first variation $\delta Y_f=\int_0^{S_f}C S\,\delta\alpha\,ds$. This follows by integrating the derivative of the adjoint times the state perturbation, with the initial perturbation zero.

At fixed $s$, the derivative in the direction $(1,Lw)$ leaves $x$ unchanged. Indeed the induced variations are $d\sigma=Lwz^4$ and $dH=-Lwz^4$. Meanwhile $x_Y=xz^4/H$. Therefore
$$
 C_\xi+Lw C_Y=C Lw z^4/H,\quad
 C_Y=-C(1+\sigma/H)z^4/H,\quad w_Y=-w z^4/H.
$$
Differentiating $S$ cancels the state derivatives of $Lw$ against the adjoint terms. Since $w$ is unchanged in the deposition direction, its partial $s$ derivative equals the derivative along the trajectory. The result is
$$
 S'=-jS+Lw'\lambda_Y,\qquad
 \lambda_Y'=j\lambda_Y+\alpha\,\frac{z^4}{H^3}S,\qquad
 j=\alpha C Lw z^4/H\ge0 .
 \tag{2}
$$
The last simplification uses $C(1+\sigma/H)/H=1/H^3$.

## The timing gain cannot offset the loss in power

Let $I(s)=\exp\int_0^s j\,dt$. Since $\int_0^{S_f}z^4 ds<1/160$,
$$
 I(S_f)\le\exp\left(\frac{13(.317)}{160(1.582)(.457)^2}\right)<1.09,\qquad
 \int_0^{S_f}z^4/H^3\,ds<.066 .
$$
The first bound also follows from $e^t\le1/(1-t)$ for $0\le t<1$. Integrate (2) backward using $(IS)'=ILw'\lambda_Y$ and $(\lambda_Y/I)'=\alpha z^4 S/(I H^3)$. With $S(S_f)=L_f w_f$ this yields
$$
 \|S\|_\infty\le1.09(13)\left(.317+.092\|\lambda_Y\|_\infty\right),
 \qquad \|\lambda_Y\|_\infty\le1+.066\|S\|_\infty .
$$
Solving gives $\|\lambda_Y\|_\infty<1.42$. In particular, for all $s$,
$$
 S(s)\ge\frac{I(S_f)}{I(s)}
 \left[7(.271)-13(.092)(1.42)\right]>0 .
$$
For an arbitrary schedule $\alpha$ interpolate to full power as $\alpha_t=\alpha+t(1-\alpha)$, $0\le t\le1$. Every interpolant satisfies the same estimates. Its terminal yield has derivative $\int C_t S_t(1-\alpha)\,ds>0$ if $\alpha<1$ on a set of positive measure. This proves the claim without assuming a particular number of switches or relying on a local extremum. It places no condition on the source after the last relevant light ray.

The argument uses the final **total** yield. The terminal payoff and adjoints would change for a visible population, and the numerical margins would need rechecking for a different emitter or geometry.
