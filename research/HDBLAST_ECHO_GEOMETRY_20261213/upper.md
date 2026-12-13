# How much angular distance can an inward path gain?

Take a shell interval of angular length $0<\ell<.12$, measured by $dx=dt/a$ along the shell. Set its start to $x=0$. Use the inward depth $y=(1/r-1/a)/B\ge0$ with $B>0$. Both endpoints have $y=0$. On a future causal curve the angular line element obeys
$$
 d\theta^2\le (1+2Ay+Qy^2)\,dx^2+2\,dx\,dy,\qquad dx\ge0 .
$$
Here $d\theta$ measures angular arc length. A future radial segment at constant ingoing null coordinate has $dx=0$, $dy\ge0$ and no angular progress. We use the differential inequality in a regular parameter so these segments are included. Where $dx>0$ this is the speed bound $\sqrt{1+2y'+2Ay+Qy^2}$, with prime denoting $d/dx$.

Write $J_{\max}$ for the supremum of the angular length minus $\ell$ over admissible inward returns. Assume $A\le a_*<.3$ and $Q\le1$ everywhere accessible, with $a_*>0$. For the lower bound assume also $A\ge a_->0$ and $Q\ge-\kappa$, $\kappa=10$, in the strip $0\le y\le.01$. The lower bound uses only this strip and assumes the metric is available throughout it. Define $c=\sqrt{1-a_*^2}$ and $b=\sqrt{\kappa+a_-^2}$. Then
$$
 \boxed{\displaystyle
 \frac{2}{\sqrt\kappa}\operatorname{arsinh}
 \left(\frac{\sqrt\kappa}{b}\sinh\frac{b\ell}{2}\right)-\ell
 \ \le J_{\max}\le\
 2\arcsin\left(\frac{\sin(c\ell/2)}{c}\right)-\ell .}
$$
For direct arithmetic checks it suffices to use
$$
 \boxed{\displaystyle
 \frac{a_-^2\ell^3}{24}\left(1-\frac{3(\kappa+a_-^2)\ell^2}{20}\right)
 \ \le J_{\max}\le\
 \frac{a_*^2\ell^3}{24}\left(1+\frac{3\ell^2}{5(4-\ell^2)}\right).}
$$
The upper bound holds on its own without the hypotheses for constructing a return. The lower bound gives an explicit causal path. It makes no assertion about the fraction of a pulse that travels along it.

## 1. Upper bound by a change of coordinates

Enlarge the right hand side by replacing $A,Q$ with $a_*,1$. With $w=y+a_*$, the new coefficient is $F=c^2+w^2$. Introduce auxiliary coordinates
$$
 U=\arctan(w/c),\qquad U_0=\arcsin a_*,\qquad
 T=cx+U-U_0.
$$
Direct expansion gives
$$
 F\,dx^2+2\,dx\,dy=\sec^2 U\,(dT^2-dU^2).
$$
Since $dU=c\,dy/F$ and $dy\ge-F\,dx/2$ when $dx>0$, the transformed curve has $dT\ge|dU|$. The same holds on constant-$x$ radial segments because there $dT=dU\ge0$. Thus the endpoints are $(0,U_0)$ and $(c\ell,U_0)$, and
$$
 |U-U_0|\le\min(T,c\ell-T).
$$
This confines even a putative deep excursion to a short coordinate interval.

For $0<\delta<.01$ set
$$
 Z=\frac{\cos(T+\delta)-\sin U\sin U_0}{\cos U\cos U_0},
 \qquad L_\delta=\arccos Z.
$$
Along the curve $|U-U_0|<T+\delta<\pi-|U+U_0|$ since $0\le U_0<.31$ and $c\ell<.12$. Hence $-1<Z<1$. Direct differentiation gives
$$
 \cos^2 U\,\big[(\partial_T Z)^2-(\partial_U Z)^2\big]=1-Z^2,
 \qquad \partial_T L_\delta>0.
$$
Consequently $dL_\delta\ge\sec U\sqrt{dT^2-dU^2}$ by the reverse Cauchy inequality for future causal vectors. Equivalently, both sides are nonnegative and subtracting their squares gives $(\partial_T L_\delta\,dU+\partial_U L_\delta\,dT)^2\ge0$. Integrate between the endpoints and take $\delta\downarrow0$. The angular length is at most
$$
 \arccos\frac{\cos(c\ell)-a_*^2}{1-a_*^2}
 =2\arcsin\frac{\sin(c\ell/2)}{c}.
$$
In the enlarged metric this bound is attained. With $q=T-c\ell/2$ and $m=a_*/\cos(c\ell/2)$, use $\sin U=m\cos q$. The endpoints have $U=U_0$, the interior has $U>U_0$, and $|dU/dT|<1$ because $m<1$. Thus $x$ increases. The length integral has integrand $\sqrt{1-m^2}/(1-m^2\cos^2 q)$ and evaluates to the displayed bound by substituting $\tan q$.

## 2. A short return inside the strip

Reduce the angular bound by replacing $A,Q$ with $a_-,-\kappa$. With $C=b/\sqrt\kappa$, the coefficient becomes
$$
 F=1+2a_- y-\kappa y^2
   =C^2-\kappa(y-a_-/\kappa)^2 .
$$
This time use
$$
 \tanh U=\frac{\kappa y-a_-}{b},\qquad
 U_0=-\operatorname{arsinh}(a_-/\sqrt\kappa),\qquad
 T=bx+U-U_0 .
$$
Then $dU=b\,dy/F$ and
$$
 F\,dx^2+2\,dx\,dy=\frac{dT^2-dU^2}{\kappa\cosh^2 U}.
$$
Put $d=b\ell/2$, $q=T-d$, $m=a_-/(\sqrt\kappa\cosh d)$. For $-d\le q\le d$ choose
$$
 \sinh U=-m\cosh q .
$$
The endpoints have $U=U_0$ and $y=0$. Since $(dU/dT)^2=m^2\sinh^2 q/(1+m^2\cosh^2 q)<1$, this path advances in $x$. Its maximum depth occurs at $q=0$ and obeys
$$
 0\le y\le\frac{a_-}{\kappa}
 \left[1-\left(1+\frac{\sinh^2 d}{C^2}\right)^{-1/2}\right]
 \le\frac{a_-\ell^2}{8(1-b^2\ell^2/24)^2}<.00055 .
$$
Here $1-(1+s)^{-1/2}\le s/2$ for $s\ge0$, and $\sinh d\le d/(1-d^2/6)$ by bounding the positive series by a geometric sum. Thus the entire path lies in the stated strip. Travel along a great circle at the speed allowed by the reduced comparison. This is causal for the original inequality since the original coefficient is at least $F$ there. The angular length at the chosen speed is
$$
 \frac{\sqrt{1+m^2}}{\sqrt\kappa}
 \int_{-d}^{d}\frac{dq}{1+m^2\cosh^2 q}
 =\frac{2}{\sqrt\kappa}
 \operatorname{arsinh}\frac{\sinh d}{C}.
$$
The equality follows by substituting $\tanh q$. This proves the lower bound after subtracting $\ell$.

## 3. Rational bounds

Write $J_+(h)$ and $J_-(h)$ for the upper and lower comparison lengths minus $h$, with $\ell$ replaced by $h$. Both vanish at zero. Differentiation gives
$$
 J_+'(h)=\sqrt{1+\frac{a_*^2 s}{1-s}}-1,\qquad
 s=\frac{\sin^2(ch/2)}{c^2}\le h^2/4 .
$$
Since $\sqrt{1+\xi}-1\le\xi/2$ for $\xi\ge0$,
$$
 J_+'(h)\le\frac{a_*^2 h^2}{8}
 \left(1+\frac{h^2}{4-\ell^2}\right).
$$
Similarly,
$$
 J_-'(h)=\sqrt{1+\frac{a_-^2 s}{1+\kappa s}}-1,\qquad
 s=\frac{\sinh^2(bh/2)}{b^2}\ge h^2/4 .
$$
The function $s/(1+\kappa s)$ increases. Using $\sqrt{1+\xi}-1\ge \xi/[2(1+\xi)]$ for $\xi\ge0$ gives
$$
 J_-'(h)\ge\frac{a_-^2 h^2}{8(1+b^2 h^2/4)}
 \ge\frac{a_-^2 h^2}{8}\left(1-b^2 h^2/4\right).
$$
Integration from zero to $\ell$ yields the two rational expressions above.
