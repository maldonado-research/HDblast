# The small decay rate limit

[Delayed reheating model and notation](delayed.md) · [Numerical check](limit.cjs)

This note sharpens the two-sided power bound for the prescribed quadratic scalar with constant damping. We fix the initial state, assume $3y_0<2$, and consider $g\downarrow0$ with $g>0$. The bath is conformal throughout. This mathematical limit extends the assumed model indefinitely. It is not an extrapolation through realistic particle thresholds.

## 1. A monotone expression for the oscillating field

Write $R=(W+V)/x^4$ for the total radiation term in the dimensionless Friedmann equation. Recall $E=Z^2+U^2$, $P=ZU$, $A=x^3e^{g\sigma}$ and $D=3y+g$. The equations give $y'=-3U^2-2R$ and $R'=2gU^2-4yR$. Define

$$
 \mathcal F=A\left(E-DP-\frac94 U^4-3RU^2\right).
$$

The derivative of the first two terms is $-D'AP=A(9U^2+6R)P$. Differentiating the last two cancels both terms proportional to $P$, giving the exact identity

$$
 \boxed{\mathcal F'=A\left[
   \left(\frac{81}4 y+\frac34g\right)U^4+(21y+3g)RU^2\right]\ge0 .}
$$

With $AE\le c_+$ as in [the energy bound](delayed.md), the right hand side is at most $c_+[(21/2)y+(3/2)g](-y')$. This gives a convergent monotone quantity and a tail estimate
$0\le\mathcal F_\infty-\mathcal F\le c_+(21y^2/4+3gy/2)$.

At $g=0$, the lower scale-factor bound becomes $x^{3/2}\ge1+(3/2)\sqrt{c_-}\sigma$, so $y\to0$. The corrections to $AE$ in $\mathcal F$ vanish. Therefore the no-decay solution defines a positive constant

$$
 J_0=\lim_{\sigma\to\infty} x^3 E\quad (g=0),\qquad
 \mathcal F(\sigma)\le J_0\le \mathcal F(\sigma)+(21/4)c_+y^2(\sigma).
$$

For $g>0$ the $gP$ term cannot simply be discarded at fixed $g$.

## 2. The slow time scale

For each fixed $u=g\sigma>0$, $AE(u/g)\to J_0$ as $g\downarrow0$. To see this, fix a large but finite time $T$. Solutions up to $T$ depend continuously on $g$. Beyond $T$ the tail estimate bounds the change in $\mathcal F$ by its expression at $T$, and the difference between $\mathcal F$ and $AE$ is bounded by $c_+[D/2+(9/4)E+3R]$. Since $y$ decreases and $E+R=y^2$, the bounds can be made small by taking $T$ large and then $g$ small. The constants $c_\pm$ remain bounded away from zero and infinity.

Set $X=g^{2/3}x$ and $Y=g^{2/3}V$. The exact rescaled equations imply

$$
 \frac{dX^2}{du}=2\sqrt{Xe^{-u}AE+Y+g^{2/3}W},
 \qquad 0\le\frac{dY}{du}\le2c_+Xe^{-u}.
$$

The earlier bounds on $x^{3/2}$ make $X$ bounded on compact intervals and strictly bounded away from zero on compact subsets of $u>0$. The displayed inequalities give equicontinuity of $X^2,Y$, hence compactness along subsequences. Integrating $V'$ by parts **up to** $u/g$ gives

$$
 Y=g^{5/3}(P_0-x^4P)+
 \int_0^u X e^{-s} \left[AE+(y-g)AP\right]\,ds .
$$

The endpoint term tends to zero because $g^{5/3}x^4 |P|\le g X c_+/2$. Also $|AP|\le c_+/2$ and $y(s/g)\to0$ for $s>0$. Dominated convergence thus yields, for every subsequential limit,

$$
 (X^2)'=2\sqrt{J_0Xe^{-u}+Y},\qquad Y'=J_0Xe^{-u},
 \qquad X(0)=Y(0)=0,\quad X(u)>0\ (u>0)
$$

with primes now denoting $d/du$.

## 3. A coefficient independent of the initial state after rescaling

Put $X=J_0^{1/3}\xi$, $Y=J_0^{4/3}\eta$, and $M=\xi e^{-u}+\eta$. The strictly increasing $\xi$ can serve as the independent variable. The system reduces to

$$
 \frac{dM}{d\xi}=e^{-u},\qquad \frac{du}{d\xi}=\frac{\xi}{\sqrt M},
 \qquad M(0)=u(0)=0.
$$

The origin is singular but the positive branch is unique. Since $M/\xi\to1$, two solutions near the origin satisfy $M\ge\xi/2$. Substituting the integral for $u$ in the integral for $M$ and using the mean-value bound on $M^{-1/2}$ shows that the norm $\sup|\Delta M|/\xi$ on $[0,a]$ is at most $(4\sqrt2/15)a^{3/2}$ times itself. Indeed the inner integral bounds the difference in $u$ by $(2\sqrt2/3)\xi^{3/2}$ times this norm, and the exponential has slope magnitude at most one. Taking $a$ small proves local equality. Ordinary uniqueness continues it for $\xi>0$. The branch extends to all $\xi$ since $M$ is increasing and $M\le\xi$.

Now $u\ge(2/3)\xi^{3/2}$, so $M$ tends to a finite positive $M_\infty$ and $\xi e^{-u}\to0$. The uniform tail bound on $g^{2/3}V$ from the [previous note](delayed.md) allows the late-time limit. We obtain

$$
 \lim_{g\downarrow0} g^{2/3}V_\infty=J_0^{4/3}M_\infty,\qquad
 \boxed{\lim_{g\downarrow0}\frac{\Delta N_{\rm eff}}{g^{2/3}}
 =\frac{B_\nu W}{J_0^{4/3}M_\infty}.}
$$

The [numerical check](limit.cjs) gives $M_\infty\simeq1.087233$. It uses $v=\sqrt{\xi}$ so $dM/dv=2v e^{-u}$ and $du/dv=2v^3/\sqrt M$. For small $v$ start from $M=v^2[1-4v^3/15+2v^6/45+O(v^9)]$ and $u=2v^3/3+2v^6/45+2v^9/2025+O(v^{12})$. We vary the starting point and step size. At $\xi=25$ the remaining integral is at most $e^{-2\xi^{3/2}/3}/\sqrt\xi$ by convexity of $\xi^{3/2}$. Convergence comparisons are numerical checks, not a rigorous enclosure of discretization error.

This coefficient describes the stated system only. Its significance is that one no-decay trajectory fixes the leading term for arbitrarily small positive widths in the mathematical model. The finite-width comparison uses the full oscillatory solutions.

## 4. Two checks with the original pulse

For the no-decay solution we can integrate in field phase $\phi=\operatorname{atan2}(U,Z)$, unwrapped continuously. With $L_x=\ln x$ and $J=x^3 E$,

$$
 \frac{dL_x}{d\phi}=\frac{y}{1-(3/2)y\sin(2\phi)},\qquad
 \frac{dJ}{d\phi}=3J\cos(2\phi)\frac{dL_x}{d\phi}.
$$

The denominator stays positive under the stated damping bound. We compare phase steps .02 and .01 over 1,000 radians, then use the monotone tail estimate. At original drag .30 and initial charge 1/3 we obtain a limiting ratio $\Delta N_{\rm eff}/g^{2/3}$ of about 1.984. At initial charge .55 it is about 1.852. Direct finite-width values at $g=.01$ are about 1.889 and 1.767. The difference illustrates why the limiting formula should not replace the resolved calculation at a chosen nonzero width.
