# Certified radius for a single visible burst

The specified one-burst yield has exactly one maximizing radius $b_*$ on $[2,6]$. Rational interval bounds give

$$
 2.26522182557 < b_* < 2.26522182559,
$$
$$
 0.001074636593724281
 \le R_{\rm vis}(b_*)\le
 0.001074636593724282.
$$

Even at the rounded radius $2.265$ the ratio $R_{\rm vis}(2.265)/R_{\rm vis}(4)$ lies between $2.46695320258$ and $2.46695320260$. The result applies to the particular conversion law below and a single burst exhausting the available mass. Optimization over multiple bursts is a separate problem.

Run `python3 -I -B visible_bound.py` in this directory. The [standalone checker](visible_bound.py) uses integer arithmetic and exact rational constants. It needs no sampled data or third-party packages.

## Variables and derivatives

Write $p=1/b$, $l=1/6$ and $c=9/8$. In the following formulas primes on functions of $p$ indicate differentiation in $p$. Set
$$
 H=\sqrt{c^2-1-p^2+8p^4},\qquad Y=\frac4{c+H},\qquad
 Q(t,Y)=(c+Yt^4)^2-1-t^2,\quad f=Q^{-1/2}.
$$
The objective in the new coordinate is
$$
 J(p)=R_{\rm vis}(1/p)=\frac{Y}{1296}F(\eta),\qquad
 F(x)=\frac{1-e^{-2x}\cos(4x)}2,\qquad
 \eta=\int_l^p f(t,Y(p))\,dt.
$$

The elementary derivatives needed for the check are
$$
 H'=p(16p^2-1)/H,\qquad H''=(48p^2-1-H'^2)/H,
$$
$$
 Y'=-YH'/(c+H),\qquad Y''=-(2Y'H'+YH'')/(c+H).
$$
Let $A_1,A_2$ denote the integrals of $f_Y,f_{YY}$ over the same interval as $\eta$. In expressions outside the integrals evaluate $f$ and its partial derivatives at $(p,Y(p))$. Then
$$
 \eta'=f+A_1Y',\qquad
 \eta''=f_t+2f_Y\,Y'+A_2(Y')^2+A_1Y''.
$$
With $F,F',F''$ evaluated at $\eta$,
$$
 1296J'=Y'F+YF'\eta',\qquad
 1296J''=Y''F+2Y'F'\eta'+Y[F''(\eta')^2+F'\eta''].
$$
Here $F'(x)=e^{-2x}(\cos4x+2\sin4x)$ and $F''(x)=e^{-2x}(6\cos4x-8\sin4x)$.

## Certified integration

On the entire interval $1/6\le p\le1/2$, the quadratic in $p^2$ gives $15/64\le H^2\le33/64$ and hence $2<Y<5/2$. For real $l\le t\le p$,
$$
 Q(t,Y)\ge c^2-1-t^2+4ct^4\ge c^2-1-1/(16c)>0.21 .
$$
In particular $0\le\eta<1$.

Fix real $Y$ in this range. On every complex disk of radius $1/32$ centered at a real integration point, $|z|\le s=17/32$. Put $v=c+(5/2)s^4$. The derivative of $Q$ in the disk is bounded in modulus by $2s+8(5/2)vs^3$. Multiplying this bound by $1/32$ and subtracting from the real lower bound leaves $\operatorname{Re}Q>1/20$. Thus the positive inverse square root continues analytically there. Writing $w=c+Yz^4$ gives
$$
 f_Y=-wz^4 f^3,\qquad
 f_{YY}=z^8(3w^2 f^5-f^3),\qquad
 f_t=(z-4Ywz^3) f^3.
$$
Since $|f|<\sqrt{20}<4.5$ and $|w|\le v$, bounds for the three integrands $f,f_Y,f_{YY}$ on each disk are $M=5,10,100$ respectively. The checker verifies the scalar comparisons.

Split $[l,p]$ into $n$ equal panels. On each panel use the eight equally spaced points including endpoints with normalized weights
$$
 \frac{1}{17280}(751,3577,1323,2989,2989,1323,3577,751).
$$
The checker verifies positivity and exactness on monomials through degree seven. Each panel half-width is at most $1/(6n)$, so its ratio to the disk radius is at most $q=16/(3n)$. Cauchy's coefficient bound gives a uniform remainder $Mq^8/(1-q)$ after the midpoint Taylor polynomial of degree seven. The exact integral and the positive quadrature each see at most this remainder times the interval length. The total absolute error for each integral is therefore bounded by
$$
 \frac{2M}{3}\frac{q^8}{1-q}.
$$

For an interval of possible $p$ values, the quadrature nodes themselves are intervals, using $t=l+(p-l)j/(7n)$. The remainder bound holds separately at every actual $p$. This gives simultaneous enclosures of $\eta,A_1,A_2$ over whole subintervals.

## Global maximum

All interval operations are rounded out to multiples of $10^{-26}$, using integer square roots. For the elementary functions the checker evaluates Taylor polynomials through order 42 at the midpoint of the enclosed argument. The remainder is below $4^{43}/43!<10^{-26}$. The absolute derivatives of sine, cosine and the exponential on nonpositive arguments are at most one. Widening by the radius of each argument box covers the variation from the midpoint.

The program subdivides each of three regions until the required sign holds on every closed subinterval, using 16 quadrature panels per integral. The reported lower bounds are rounded down.

| Range in $p$ | Quantity | Lower bound | Certified subintervals |
|---|---|---:|---:|
| $[1/6,0.43]$ | $J'$ | 0.00006083 | 17 |
| $[0.43,0.45]$ | $-J''$ | 0.01484351 | 1 |
| $[0.45,1/2]$ | $-J'$ | 0.00002158 | 5 |

Thus $J'$ decreases strictly through zero once in the middle region. With 512 panels the check gives $J'(1/2.26522182557)<0$ and $J'(1/2.26522182559)>0$. The reversal of the radius order comes from $p=1/b$.

For the peak value use 1024 panels at $p_c=1/2.26522182558$. The trial value $J(p_c)$ is a lower bound for the maximum. Concavity gives the upper bound $J(p_c)+J'(p_c)(p_*-p_c)$ using the enclosed root $p_*=1/b_*$. The comparison at $b=2.265$ and $b=4$ uses 256 panels at each point. The script checks the strict inequality against $2.46695$ independently of the rounded output.
