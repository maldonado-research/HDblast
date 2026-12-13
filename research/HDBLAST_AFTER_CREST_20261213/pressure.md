# How long must the potential stay high?

A brief visit to the top cannot by itself reverse the contraction. A first turn within 3.6 proper units of the final crossing defined below requires the **ordinary time average of the potential to exceed 97.93% of its peak** during that interval. Motion and both fluxes make the requirement stricter.

## Scope and acceleration

Use the [finite shell equations](../HDBLAST_MANY_WAVES_20261213/model.md) and the [full input calculation](../HDBLAST_MANY_WAVES_20261213/turn.md). Time here starts at the **last** crossing of $H=-b$, $b=.013058$, before a proposed regular first zero at $T$. Each input ends with $H<-b$. Assume the same equations, continuous $H$, no impulses, piecewise continuous forcing, $10^{-4}\le\alpha(T)\le1$ and $0\le V\le p=.01272$ on this interval. Only the potential range enters. Its shape can change, provided the earlier endpoint bound still holds. A nonnegative radiation component with pressure one third of its density may be included in $r_+$ if its transfer conserves total shell energy and the acceleration equation retains the stated form.

Write
$$
 x=\alpha^2,\quad P(V)=4V+2V^2,\quad C=P(p),\quad A=.0452588,\quad
 \mathcal D=1+2\xi(1+e),\quad
 \Pi=P(V)-\frac{(1+e)u^2+F+P_r}{\mathcal D}.
$$
Here $\Pi$ is the scalar contribution to acceleration after motion and the two fluxes are deducted. It is in the model's normalized units. We claim that
$$
 \dot H<\Pi-A/x-2H^2,\qquad \ddot x<2\Pi x-2A. \tag{1}
$$
To check the division by $\mathcal D$, put $z=u^2/2+r_+$. The trace estimate in Sections 3–4 of the full input calculation uses only $0\le V\le p$ and gives $\alpha(T)>.94$. Its curvature margin is $1/4.7^2-.0000105-A>5\times10^{-8}$. For $z\le1$, $\mathcal D-1<10^{-43}$. Replacing $P(V)-A/x-2H^2$ by $\mathcal D$ times that expression in the numerator costs at most $10^{-43}$ because $A/x+2H^2<1$. For $z\ge1$, before maximizing the trace, $(1+e)|\mathcal T_+|<.001z^2$ and $\mathcal D-1<10^{-43}z$. The term $-2z^2$ absorbs this cost and the constraint error. This proves (1) almost everywhere. No bound on the incident amplitude beyond local regularity is needed.

## A rejection test at any time

Suppose $\Pi\le M$ until the proposed turn from some time $s<T$, with $M>0$. Put $\ell=\sqrt{2M}$, $d=T-s$. Integrating (1) against $\cosh(\ell(T-t))$ gives
$$
 \int_s^T x(t)\cosh(\ell(T-t))(\Pi(t)-M)\,dt
 >-x(s)H(s)\cosh(\ell d)+(A-Mx(s))\frac{\sinh(\ell d)}{\ell}. \tag{2}
$$
The left side is nonpositive, so
$$
 M-A/x(s)>-\ell H(s),\qquad
 d>\frac{1}{\ell}\operatorname{atanh}\!\left(\frac{-\ell H(s)}{M-A/x(s)}\right).
$$
A state failing the first inequality cannot turn as long as that ceiling persists. At $s=0$, $x(0)\le1$ yields $M>M_* = A+b^2+b\sqrt{2A+b^2}$. Thus the highest potential attained must exceed **96.4245% of $p$**. More strongly, (2) is valid for any positive comparison constant even without a ceiling. At $M=M_*$ its right side is positive for $s=0$. The mean of $\Pi$ weighted by $x(t)\cosh(\sqrt{2M_*}(T-t))$ must exceed $M_*$. Since $P(V)\le CV/p$, the corresponding weighted mean of $V/p$ exceeds .96402.

| Upper limit on $V/p$ over the interval | Required $T$ above |
|---:|---:|
| 1 | 2.72817 |
| .99 | 3.1719 |
| .98 | 3.8733 |
| .97 | 5.3945 |
| .965 | 8.5888 |
| .964245 | Turn excluded |

## The time integral and the ordinary average

Let $k=\sqrt{2C}$, $g=C-A$, $t_0=\operatorname{atanh}(kb/g)/k$ and
$$
 w(t)=A/C+(g/C)\cosh(kt)-(2b/k)\sinh(kt),\qquad h=\dot w/(2w).
$$
This is the comparison at maximum potential, unit initial radius and zero losses. It reaches $h=0$ at $t_0$, with $w_0=w(t_0)=(A+\sqrt{g^2-2Cb^2})/C$.

Set $R=C-A/x-2H^2$ and $L=C-\Pi\ge0$. For either $\theta=1$ or $\theta=[\Pi-A]_+/g$ where $[z]_+=\max(z,0)$, we have $0\le\theta\le1$ and
$$
 \dot x=2xH\le\theta\,2xH,\qquad \dot H<R-L\le\theta R .
$$
The last inequality uses $R\le g$. Put $q(t)=\int_0^t\theta\,dt$. Up to $q=t_0$, $x\le w(q)$ and $H\le h(q)$. Indeed the comparison pair satisfies both differential inequalities with equality in the bounds involving $\theta$. Each right side is nondecreasing in the other variable. The sum of the positive parts of the two differences has derivative bounded above by a local Lipschitz constant times that sum, and starts at zero. This argument also covers intervals where $\theta=0$. With $x\le w(q)$,
$$
 (H-h(q))'<-2\theta(H+h(q))(H-h(q))
$$
in proper time, giving strict inequality at positive times by an integrating factor. Thus $q(T)>t_0$. In particular $\Pi>A$ must hold for **more than 2.72817 proper units** in total, even if the interval is much longer.

With $\theta=1$, on $[0,t_0]$ we have $H^2\ge h^2$ and $A/x\ge A/w$. Afterward $x\le w_0$ by contraction. Integrating (1) over the whole interval and using $\dot h=C-A/w-2h^2$ up to $t_0$ gives
$$
 \boxed{\int_0^T (C-\Pi)\,dt < (C-A/w_0)(T-t_0)<.00437502(T-2.72817).}
$$
The integral includes the deficit of the potential **and** the motion and flux terms. Since $L\ge C(1-V/p)$, dividing the bound by $CT$ limits the ordinary mean shortfall. On the set where $V\le.9p$ we also have $L\ge C-P(.9p)$.

| Deadline for $T$ | Integral below | Mean $V/p$ above | Time at $V\le.9p$ below |
|---:|---:|---:|---:|
| 3 | .001190 | .9922 | .231 |
| 3.6 | .003815 | .9793 | .741 |
| 4 | .005565 | .9728 | 1.081 |
| 5 | .009940 | .9611 | 1.931 |

The [rational checks](pressure.py) use downward sums for the inverse hyperbolic tangent and squared inequalities for positive roots. These are necessary conditions. They give neither a solution of the matter dynamics nor an estimate of heat produced.
