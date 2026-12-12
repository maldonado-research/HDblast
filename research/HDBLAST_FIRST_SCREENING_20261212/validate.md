# A second way to predict the first electric peak

In this **fixed-coefficient control**, the first peak is about **0.02817671** in units of the reference electric field. The field then falls to a small **positive** minimum near $0.00006284$. An independent inequality requires $y<0.0281768$ for the positive sweep tested here. Both results assume the same collisionless local source. The inequality does not cover a changing shell drive.

## Solve in potential instead of time

Use the dimensionless variables of the kinetic calculation. Set the relative shell radius to one, the pump coefficient to $g=0.5$, the magnetic evolution coefficient to $c=3/(4.7\Omega L)$, $q=.303$, $\mu=m/\Omega$ and $C=q^2/(2\pi^2)$. With $x_0=\sqrt{10^{-35}}$, begin at $x=x_0$, $y=0$, $A=0$ and zero particle density. A dot denotes the time derivative in $s$. The control equations are
$$
\dot x=c y,\qquad \dot y=g x-J_{\rm cond}-J_{\rm birth},\qquad \dot A=y.
$$
On the first positive branch, use $A$ as the clock. Then $x=x_0+cA$. Write $F=y^2/2$, $b=g x_0$, $\lambda=gc$, and
$$
p(F)=\frac C\pi\,y\,\exp(-\pi\mu^2/y),\qquad p(0)=0 .
$$
The factor $p(F)\,dA$ counts both members of each created pair in the energy normalization. Given a creation potential $u$, the longitudinal momentum is $d=A-u$ and the average is over transverse momentum squared $y(u)z/\pi$ with measure $e^{-z}dz$ for $z\ge0$. Define $r=\sqrt{\mu^2+d^2}$ and $\omega=\sqrt{r^2+yz/\pi}$. Integrating over $z$ gives
$$
\begin{aligned}
L(d,y)&=\langle\omega\rangle=r+\frac{\sqrt y}{2}\operatorname{erfcx}\!\left(r\sqrt{\pi/y}\right),\\
M(d,y)&=\langle1/\omega\rangle=\frac{\pi}{\sqrt y}\operatorname{erfcx}\!\left(r\sqrt{\pi/y}\right).
\end{aligned}
$$
Here $\operatorname{erfcx}(w)=e^{w^2}\operatorname{erfc}(w)$. Substitution of $\omega$ for $z$ gives $M$, and integration by parts gives $L$. At $y=0$ use the continuous limits. The coefficient $L$ in the integral is distinct from the length scale in $\Omega L$.

Integrating the electric work equation gives one causal Volterra equation,
$$
F(A)=bA+\lambda A^2/2-\int_0^A p(F(u))\,L(A-u,y(u))\,du .
$$
Differentiating the integral recovers both $J_{\rm cond}=\int_0^A p(F(u))\,d\,M(d,y(u))\,du$ and $J_{\rm birth}=p(F(A))L(0,y(A))$. The upper-limit term pays for creating the particles. The equation cannot simply be continued across a reversal because $A$ would cease to be a one-to-one clock.

## A signed memory identity

Define the excess above longitudinal energy and the auxiliary variable
$$
\Delta(A)=\int_0^A p(F(u))[L(A-u,y(u))-(A-u)]du,\qquad U=F+\Delta.
$$
Then $U''=\lambda-p(F)$, with primes now referring to $A$. Put $V(F)=\int_0^F p(z)dz$. For any prefix ending at $T$,
$$
\frac12 U'(T)^2-\lambda U(T)+V(F(T))
=\frac12 b^2-I(T),\qquad
I(T)=\int_0^T p(F(A))\,\Delta'(A)dA\ \ge\ 0 .
$$
The equality follows by differentiation. The sign is an integrated statement. There is no assumption that $\Delta'$ always has one sign, and $I$ is not an entropy.

To prove the sign, for lag $d\ge0$ set
$$
K(d,y)=1-dM(d,y)\ge0 .
$$
For fixed $d$, $K$ increases weakly with $y$. Since $\partial_d(L-d)=-K$ and $L-d$ tends to zero, $\int_0^\infty K(d,y)\,dd=L(0,y)$. Write $P(u)=p(F(u))$ on $[0,T]$ and extend it by zero outside. Let $Y(P)$ be the inverse of $y\mapsto p(y^2/2)$ on nonnegative fields. Substituting in $I$ and exchanging the two finite contributions gives
$$
I(T)=\int_0^\infty\!\!dd\int_{\mathbb R}
G_d(P(u))[P(u)-P(u+d)]du,\qquad G_d(P)=P K(d,Y(P)).
$$
The first contribution is the integral of $P^2 L(0,Y(P))$. The second follows by setting $A=u+d$ in the term containing $K$. Both are finite for a bounded field on a finite interval. Each $G_d$ is increasing, so its primitive $B_d(P)=\int_0^P G_d(w)dw$ is convex. The inner integrand is at least $B_d(P(u))-B_d(P(u+d))$. Its integral lower bound vanishes by translation. This proves the claimed sign.

## An upper bound with rational margins

Suppose there is a first crossing of $y_*=0.0281768$ before or at $A=3{,}000{,}000$ on this positive branch. Up to and including that point, $p<4.6\times10^{-9}$ and $\mu^2+y/\pi<R^2$ for $R=.303$. Concavity of the square root gives
$$
0\le L(d,y)-d\le\sqrt{d^2+R^2}-d\le\min(R,R^2/(2d)).
$$
Use the first estimate on $[0,R]$. The next 24 doubling intervals $[2^jR,2^{j+1}R]$ cover the remaining lags since $2^{24}R>3{,}000{,}000$. Each contributes at most $R^2/2$ before multiplying by the bound on $p$. Thus $\Delta < 13R^2(4.6\times10^{-9})$. The identity forces
$$
V(y_*^2/2)\le b^2/2+\lambda(y_*^2/2+\Delta)<2.79960\times10^{-13}.
$$
But
$$
V(y_*^2/2)=\frac{q^2}{2\pi^3}\int_0^{y_*} z^2 e^{-\pi\mu^2/z}dz > 2.79962\times10^{-13}.
$$
For this lower bound take 4,096 equal midpoint intervals. The second derivative of $z^2 e^{-a/z}$ is $e^{-a/z}(2+2a/z+a^2/z^2)>0$ for $a,z>0$, so each midpoint underestimates its interval average. The [checker](validate.py) uses rational bounds $3.14159265358<\pi<3.14159265359$, bounds $\Omega L$ and $\mu$ by fourth powers, and rounds $(1-x/2^{40})^{2^{40}}$ downward at every squaring to bound $e^{-x}$ from below. A positive truncated series for $e^x$ bounds the source from above. The two inequalities conflict. This proves the ceiling under the control assumptions, independently of time stepping. The large upper limit on $A$ is a convenient sufficient range. We did not simulate a sweep that long.

## Numerical control and checks

We solve the Volterra equation on a uniform grid in $A$. At each point use the trapezoidal rule for earlier creation events and five fixed-point iterations for the endpoint. The lower endpoint and its derivatives vanish. We optionally subtract $h^2 f'(A)/12$ from the trapezoid for each integrand $f(u)$, differentiating in $u$. For energy the required derivative is $d[p(F(A))L(0,y(A))]/dA$. Obtain it using $F'=b+\lambda A-J_{\rm cond}-J_{\rm birth}$ and $\partial_y L(0,y)=[L(0,y)-\mu^2 M(0,y)]/(2y)$. For the conduction current the endpoint derivative is $-p(F(A))M(0,y(A))$. For $\Delta$ add $p(F(A))$ to the energy integrand derivative. This correction aims to reduce mesh sensitivity. It provides no certified quadrature error bound.

A quartic interpolant of five energy samples locates the first peak. At the first minimum we refine the zero of $F'$ by recomputing the current from the earlier crossings. The exponentially small source underflows over the whole minimum bracket. We check the identity by summing $\tfrac12(P_i+P_{i+1})(\Delta_{i+1}-\Delta_i)$. The contribution $V(F_{\min})$ is negligible at the displayed precision since $p(F_{\min})$ is exponentially small.

| Potential step | Correction | Peak $A$ | Peak $y$ | Minimum $A$ | Minimum $y$ |
|---|---|---:|---:|---:|---:|
| 1 | Yes | 1186.937618 | .02817670841 | 2373.873486 | .00006286983 |
| .5 | Yes | 1186.937724 | .02817670739 | 2373.873699 | .00006284547 |
| .25 | Yes | 1186.937729 | .02817670734 | 2373.873710 | .00006284291 |
| .125 | Yes | 1186.937729 | .02817670734 | 2373.873710 | .00006284275 |
| .125 | No | 1186.937729 | .02817670734 | 2373.873710 | .00006284168 |
| .0625 | Yes | 1186.937729 | .02817670734 | 2373.873710 | .00006284274 |

At the finest minimum $I\simeq1.4383\times10^{-18}$ while $\lambda\Delta\simeq4.57\times10^{-20}$. In the identity this difference is almost entirely $\lambda F_{\min}$, as the slope and source terms are tiny. The relative discrepancy divided by $I$ is below $10^{-7}$. A positive minimum in this control does not determine whether the electric field reverses when the pump changes with time.

Run the following in this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B validate.py
~~~

The checks compare [six archived runs](validate.json), re-evaluate both transverse moments at 16 points using direct integration, and test the inequality margins. Each sample gives potential, field, conduction current, birth current, charged energy and external work in that order. These are controls of the same production law with an independent choice of variable, solver and transverse integration. Their agreement cannot establish the microscopic accuracy of the source law.
