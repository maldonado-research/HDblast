# A second post-pulse calculation

[replay.py](replay.py) uses the same states supplied at the pulse cut. It keeps the mass parameter $\mu$ and chooses the contracting root for the initial expansion rate. It evolves the bulk term $m=\mu/a^4$ directly.

Write $e$ for the material density including $x^2/2$ and $L=b^2u^2$ for power lost to the bulk. Define $P=\sqrt{e(2+e)+m}$. The constraint $H^2+1/a^2=P^2$ gives

$$
\theta=\operatorname{asinh}(a H),\qquad
H=P\tanh\theta,\qquad a=\cosh(\theta)/P.
$$

Differentiating $\sinh\theta=\dot a$ gives the evolution law even at $H=0$,

$$
\dot\theta =
\frac{e(2+e)-m-(1+e)(3u^2+2x^2+4r)-L}{P},
\qquad
\dot m=2(1+e-H)L-4Hm.
$$

A turn corresponds to $\theta$ rising through zero. After a turn the code records the first downward crossing, if one occurs, and follows the ensuing contraction. During either contraction it stops at $a^{-2}=2m$ if $\theta<0$. While contraction continues, $\mu$ cannot decrease and $a$ shrinks. The inequality $a^2\le2\mu$ then persists. With nonnegative density and power the expansion equation implies $\dot H\le a^{-2}-2m\le0$, which precludes a turn for as long as these equations apply.

An implicit Radau solver advances $\theta,\phi,u,x,r,m$ plus a check variable $N$ with $\dot N=H$ and $N(0)=\ln a(0)$. These examples clear the crest and its short shoulder on their first climb. The solver treats the two potential joins as terminal events on their respective branches. It restarts after each join and uses displacement from the minimum on the final quadratic branch. It checks at accepted steps that the field stays in that region. The reported radius diagnostic is the largest sampled $|N-\ln(\cosh(\theta)/P)|$. Radiation and the bulk term are evolved without logarithms. The code reports times since the pulse cut in receiver proper time.

This comparison checks the subsequent evolution and the treatment of the constraint. It shares the launch, material law and initial data. Agreement between solvers gives a numerical check and carries no rigorous error guarantee.
