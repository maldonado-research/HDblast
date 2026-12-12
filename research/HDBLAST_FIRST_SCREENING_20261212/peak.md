# Enclosing the first maximum with finite acceleration

In two fixed-drive controls the positive electric field has a first maximum within the following **strict bounds**. These results retain the energy needed to create each pair, its transverse momentum and the delay in accelerating to high longitudinal speed.

| Drive | First maximum above | First maximum below |
|---|---:|---:|
| $g=0.5$ | 0.028176 | 0.0281768 |
| Frozen $u=0.156$ | 0.031896 | 0.0318973 |

The proof applies to the continuum local production law in [the integral calculation](validate.md). The second run freezes the scalar speed at a value suggested by the shell calculations. Neither bound covers a changing shell drive. See [the immediate-acceleration comparison](oscillator.md) for a simpler model.

## Setup and input margins

Use the notation and [signed memory identity](validate.md) of the independent control. The radius is 4.7, $x_0=\sqrt{10^{-35}}$, and $y$ and the initial density of charged particles are zero at contact. Take $q=.303$, $m=.000511$ GeV, $M_4=2.435\times10^{18}$ GeV and $L=50\times10^{-6}/(1.973269804\times10^{-16})$ in inverse GeV. In both cases
$$
\Omega^2=q\sqrt{6}(M_4/L)\sqrt{2\times10^{-25}},\quad
\mu=m/\Omega,\quad c=\frac{3}{4.7\Omega L},\quad b=g x_0,\quad \lambda=gc .
$$
For the second case use $g=(5201356182.053545\times .156-3/4.7)/(\Omega L)$.

Use $A$ as independent variable, primes for its derivatives, $F=y^2/2$ and
$$
p(F)=\frac{q^2}{2\pi^3}y e^{-\pi\mu^2/y},\qquad
P(A)=p(F(A)),\quad V(F)=\int_0^F p(z)dz,\quad U=F+\Delta.
$$
Here $\Delta$ is the integrated excess of charged energy above the longitudinal contribution. The integral calculation gives
$$
U''=\lambda-P,\qquad
\tfrac12 U'^2=\tfrac12 b^2+\lambda(F+\Delta)-V(F)-I,\qquad
I(A)=\int_0^A P(v)\Delta'(v)\,dv\ge0 .
$$
The solution starts with $F'(0)=b>0$. The integral equation has a regular local solution in $A$. In particular, its kernel $p(F)L(d,\sqrt{2F})$ extended by zero for $F\le0$ is locally Lipschitz in $F$, uniformly on compact lag intervals. The exponential dominates the square-root factors and their inverse powers as $F\downarrow0$. Integration is a contraction on sufficiently short intervals and can be continued while $F$ stays bounded. The time $\int_0^A dA/y$ is finite near zero because $F\sim bA$.

The following constants specify two intermediate field levels and an upper bound on $P$ up to the proposed upper peak.

| Drive | $y_0$ | $y_1$ | $p_*$ |
|---|---:|---:|---:|
| $g=0.5$ | .020 | .027 | $4.6\times10^{-9}$ |
| Frozen $u=.156$ | .023 | .030 | $1.5\times10^{-8}$ |

Let $y_-,y_+$ be the two peak bounds for the chosen row. For $0\le y\le y_+$ the checker gives $p(F)<p_*$ and $\mu^2+y/\pi<R^2$ with $R=.31$. The mean kernel obeys $L(d,y)-d\le\min(R,R^2/(2d))$. The interval $[0,R]$ and 14 successive doubling intervals cover all lags up to 4,000. Consequently
$$
0\le\Delta\le D_*=8R^2 p_*
$$
as long as $A\le4000$ and the upper peak has not been exceeded. At a first crossing of $y_+$ the identity requires $V(y_+^2/2)\le b^2/2+\lambda(y_+^2/2+D_*)$. [Rational comparisons](peak.py) give the strict opposite inequality in each row. Thus the upper bound holds on that interval of the positive branch.

## Reaching a stationary point

Work up to the first stationary point of $F$. On this increasing branch the memory term satisfies
$$
0\le\Delta'(A)=P(A)L(0,y(A))-\int_0^A P(v)K(A-v,y(v))dv\le p_*R .
$$
Indeed $K=1-dM$ is nonnegative and nondecreasing in the field, and $\int_0^\infty K(d,y)dd=L(0,y)$. Replacing the previous $P,y$ by the current values in the integral gives the lower bound. Hence $I\le p_*\Delta$ on the rising branch.

1. **Low field.** Up to $A=1$, $2F\le2b+\lambda<10^{-8}$. The total current is bounded by $p(F)(A+R)$ since each longitudinal speed is at most one. At field $10^{-4}$ this bound with $A=1$ is already below $10^{-18}<b$. Subsequently, until $y_0$, we have $P<\lambda/4$ and $A\ge1$. Therefore $F'>.6\lambda A$. Since $.3\lambda(1000^2-1)>y_0^2/2$, the solution reaches $y_0$ by $A=1000$.

2. **Intermediate field.** The function $H(F)=\lambda F-V(F)$ is concave because $p$ increases. At both endpoints of the range $y_0\le y\le y_1$, $H>9\times10^{-14}$, hence this holds throughout. The identity implies $U'^2/2\ge H-p_*D_*$. Since $U'\ge F'\ge0$ before the first stationary point, the verified margin
$$
2(9\times10^{-14}-p_*D_*)>(4\times10^{-7}+p_*R)^2
$$
gives $F'>4\times10^{-7}$. Both rows satisfy $(y_1^2-y_0^2)/2<1000(4\times10^{-7})$. Thus $y_1$ is reached by $A=2000$.

3. **Above the second level.** At $y_1$ the source exceeds $3\lambda$. Continued increase gives $U''<-2\lambda$, while $U'\le b+\lambda A<2001\lambda$ at the second level. Keeping $F'\ge0$ until $A=4000$ would force $U'$ to be negative there. A first stationary point must intervene.

## A strict maximum and its lower bound

Call the first stationary point $T$. It lies above $A=1$ and has $y(T)>y_1$. Throughout its preceding unit in $A$, $F'\le b+4000\lambda<4001\lambda$. The field in that unit is therefore above $y_1-.0005$ since
$$
(y_1-.0005)^2/2<y_1^2/2-4001\lambda .
$$
This ensures $P>2\lambda$ over the entire last unit. The derivative of the birth current vanishes at $T$ because $F'(T)=0$. The derivative of the conduction current integrates $P$ against
$$
L_{dd}(d,y)=\left\langle\frac{\mu^2+yz/\pi}{(d^2+\mu^2+yz/\pi)^{3/2}}\right\rangle
\ge \frac{\mu^2}{(d^2+R^2)^{3/2}} .
$$
First bound the numerator below by $\mu^2$, then apply convexity to the inverse power. The derivative has no term at lag zero because $L_d(0,y)=0$. Integrating the lower estimate over just $0\le d\le1$ gives a conduction-current derivative above $2\lambda\mu^2/(R^2\sqrt{1+R^2})>\lambda$. Hence $F''(T)<0$ and $y$ has a strict first maximum there.

At $T$, $U'=\Delta'\le p_*R$. From the identity and $I\le p_*\Delta$,
$$
H(F(T))\le\tfrac12(p_*R)^2+(p_*-\lambda)D_*.
$$
On the other hand the checker gives $H(y_-^2/2)$ strictly greater than this upper limit. Beyond $y_1$, $H$ is strictly decreasing because $p>3\lambda$. This proves $y(T)>y_-$.

## Verification

Run the following in this directory.

~~~sh
python -I -B peak.py
~~~

The [checker](peak.py) uses the same rational enclosures of $\pi,\mu$ as the [integral solver](validate.md) and bounds $\Omega L$ between 452540941.06 and 452540941.07 by fourth powers. For $V$ it uses 4,096 equal midpoint intervals for a lower bound and 4,096 trapezoids for an upper bound on the integral of the convex function $z^2e^{-\pi\mu^2/z}$ over $[0,y]$ with coefficient $q^2/(2\pi^3)$. For positive $x<2^{40}$ it rounds the bounds $(1-x/2^{40})^{2^{40}}\le e^{-x}\le (1+x/2^{40})^{-2^{40}}$ outward after each squaring. These arithmetic checks use no input simulation or fitted peak value.
