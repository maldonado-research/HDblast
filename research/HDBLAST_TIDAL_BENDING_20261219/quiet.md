# What changes if the core starts without waves?

[General bound](response.md) · [Vacuum core equation](intrinsic.md) · [Launch compatibility](extension.md) · [Interval checks](bounds.py)

Take the same active-patch quadrupole, normalization and marker law as in the general bound. Now set the initial core wave and its time derivative to zero. Allow subsequent forcing through the boundary. The two tidal traces $E,M$ can no longer be varied independently. The combination $\mathcal W=dE+\lambda M$ is Robin data, a combination of a wave's value and normal derivative.

For $0<T\le .79$ in emitter proper time, a necessary condition for $X(T)\le1$ is
$$
 \boxed{\|\mathcal W\|_{L^2(0,T)}
 \ \ge\ \frac{D(\cosh(sT)-1)}{N(T)} .}
$$
The right side is approximately **1.150176** at the radius-6 cutoff and **1.530995** at the lifetime cutoff. These numbers use a different norm from the general test. The general test and $|\mathcal W|\le\sqrt{d^2+\lambda}\sqrt{E^2+\lambda M^2}$ alone cannot give this conclusion. For example, a cancellation between the two tidal terms could leave $E$ large. The core wave equation limits that possibility.

Zero initial core waves allow a perturbed emitter only with compatible exterior data. Imposing an additional unperturbed gap and a regular switch front can exclude the example before this test applies.

## From boundary forcing to the tidal field

Use $t$ for emitter time, $\eta=t/A$ for static core time and $x=\arctan e-\arctan r$ for inward distance in the optical coordinate. With $\Psi=r^{7/2}E$, equation (4) of [the core derivation](intrinsic.md) reads
$$
 \Psi_{\eta\eta}-\Psi_{xx}+\mathcal V\Psi=0,\qquad
 -\Psi_x+\beta\Psi=A e^{7/2}\mathcal W(A\eta)
 \quad\text{at }x=0,\qquad \beta=A(c/2+d)=26/15 .
$$
Here $e$ in the prefactor denotes the source radius. The potential at $\zeta=\arctan e-x$ is $35/(4\sin^2\zeta)-1/(4\cos^2\zeta)$. An impulse at the boundary can affect it again within the stated time only through
$$
 0\le x\le\eta,\qquad \eta+x\le .384,\qquad 0<\mathcal V<15 .
$$
Indeed $.79/A<.384$, so the relevant depth is at most .192. The interval calculation bounds the sine at the deepest point. No reflection from the center is possible within this interval.

Let $f$ be the response to unit impulse in the Robin condition at zero static time. The free boundary impulse is $f_0(\eta,x)=\exp[-\beta(\eta-x)]$ behind the front, zero ahead. The retarded Green function for an interior source at $y\ge0$, with time lag $v$, is
$$
 G_\beta(v,x,y)=\tfrac12 {\bf1}_{v\ge|x-y|}
 +\left(\exp[-\beta(v-x-y)]-\tfrac12\right){\bf1}_{v\ge x+y}.
$$
The first term is the full-line wave kernel. The second travels from the boundary and gives $(-\partial_x+\beta)G_\beta=0$ at $x=0$ for $y>0$, including cancellation of the two front delta terms. Hence $0\le G_\beta\le G_0$, where $G_0$ uses a Neumann boundary. Write $Kf=G_\beta*(\mathcal V f)$ with the integration over earlier times and positive depth. Then $f=f_0-Kf$.

A bound on $Kf_0/f_0$ controls both signs. Dominate by 15 times the Neumann integral and reflect the source evenly. At a point $(\eta,x)$ let $u=\eta-x$, $v=\eta+x$. In the reflected integral the null coordinates $p=\eta'-y$, $q=\eta'+y$ fill $[0,u]\times[0,v]$ with kernel and Jacobian giving a factor $1/4$. The free source is $\exp[-\beta\min(p,q)]$. Over this rectangle $\min(p,q)$ has mean $u/2-u^2/(6v)\ge u/3$ and lies between zero and $u$. Convexity bounds the exponential above by its chord on this interval. Thus
$$
 0\le\frac{K f_0}{f_0}
 \le \frac{15uv}{4}\frac{2\exp(\beta u)+1}{3}
 \le\frac{15(.384)^2}{4}\frac{2\exp(.384\beta)+1}{3}<.91 .
$$
Use the limit on the front. The positive operator $K$ contracts in the supremum norm weighted by $1/f_0$ on this triangle. Pairing successive terms in the inverse gives $f=\sum_{j\ge0}K^{2j}(f_0-Kf_0)\ge0$. The integral equation then gives $f\le f_0$.

At the layer, changing variables back to proper time cancels the factor $A$ from the forcing. Therefore
$$
 E(t)=\int_0^t k(t-v)\mathcal W(v)\,dv,\qquad
 k(q)=f(q/A,0),\qquad 0\le k(q)\le 1 .
$$
The formula extends to square-integrable inputs on the finite interval by continuity. The sign proof uses the quadrupole potential and time bound. It makes no claim for arbitrarily large angular degree or late-time echoes.

## Apply the surface bound

Substitute this expression into the [endpoint response](response.md). The coefficient of $\mathcal W(v)$ in $X(T)$ is
$$
 -H(v)/D+\int_v^T w(r)k(r-v)\,dr .
$$
The integral lies between zero and $.04(T-v)S(T-v)/2$ by $w(r)\le .04S(T-r)$ and convexity of $S$ through the origin. In particular $D$ times the integral is at most $.025H(v)$. Thus the absolute coefficient is at most $H(v)/D$. The same Cauchy–Schwarz argument now gives the stated bound.

Without marker response the minimizing Robin history in the reduced wave and surface problem is proportional to $S(T-t)$. Smooth histories vanishing near the initial corner approximate this profile in the norm. Such a mathematical control need not be attainable by a prescribed exterior, a physical stress law or a receiver. A separate exterior solution is needed to answer that question.
