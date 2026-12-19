# A finite-time bound on the tidal forcing needed to oppose a bend

[Overview](README.md) · [Invariant surface variables](intrinsic.md) · [Initially quiet core](quiet.md) · [Interval checks](bounds.py)

Fix the emitter radius $e=9/5$ and angular degree $\ell=2$. Time $t$ is emitter proper time in AdS units. Normalize one real harmonic and its infinitesimal seed so that the signed curvature amplitude $X(0)=1$. All perturbations below are linear coefficients per unit seed. In a core with unchanged AdS geometry $X$ is the proper normal graph displacement. With core gravity perturbed, $X$ is a spatial trace of extrinsic curvature divided by $D$. The spatial shear also depends on $M$. Controlling this one amplitude is a weaker requirement than full stability.

Assume $\dot X(0)=0$ and zero initial perturbations of the expansion, comoving density gradient, marker density and marker fractions. These data describe an **active emitting interval** with compatible exterior data. The [launch test](extension.md) shows why transplanting the example to an undisturbed spherical gap can fail.

## Result

Write $A=\sqrt{1+e^2}$, $a=e/A$, $c=A/e$, $d=c-a$, $g=3c-a$, $\lambda=8/e^2$, $D=5/e^2$ and

$$
 s^2=D-A^{-2}>0,\quad S(t)=\sinh(st)/s,\qquad
 N(T)=\left[\frac{\sinh(2sT)/(4s)-T/2}{s^2}\right]^{1/2}.
$$

For every $0<T\le .8$ and any finite mixture of positive marker gains summing to one with arbitrary positive response times, the following hold. Both limiting cases, zero response and instantaneous response, are included.

1. If the core tides vanish, $\cosh(sT)\le X(T)\le X_{\rm instant}(T)$. Ordering the response times from slow to fast increases this terminal amplitude for the specified initial data.
2. Allow core tides $C_{nUnU}=EY$ and $C_{UnUi}=M D_iY$. For $X(T)\le1$ it is necessary that

$$
 \boxed{\left(\int_0^T(E^2+\lambda M^2)\,dt\right)^{1/2}
 \ \ge\ \frac{D(\cosh(sT)-1)}{\sqrt{d^2+\lambda}\,N(T)} .}
$$

This norm measures two components of the linear Weyl curvature with the angular gradient weight. It is not the energy in gravitational waves. The endpoint test includes passage through zero to a large negative displacement. It does not constrain all earlier amplitudes. Its constant is sharp when the two histories may be prescribed freely and the response tends to zero. Actual Einstein solutions satisfy further restrictions.

| Source time | Tide-free lower | Tide-free upper | Necessary tidal norm |
|---|---:|---:|---:|
| 0.436969435 | 1.12743341 | 1.12996844 | 0.72141057 |
| 0.789100030 | 1.43540589 | 1.46251264 | 0.96026700 |

Values are rounded. The two times come from the [spherical causal clocks](../HDBLAST_CAUSAL_REPLY_20261218/README.md) for reception by radius 6 and the limiting emission label for the receiver's entire future. The latter requires the model to continue through the first opportunity for a reply. Neither time is a measured cosmological age.

## A positive integral equation

Use [the surface system](intrinsic.md) and define $y=-\nu$, $R=-F_1$, $B=(3c+a)D$ and $b=8\Sigma+j/2=g-j/2$, where $j=g-8\Sigma$ and $\dot j=j(g-j)$. Here $R$ is the perturbation of the emission law with reversed sign. Set $u=-\mathcal W/D=-(dE+\lambda M)/D$. Then

$$
 \ddot X=s^2 X+R+u,\qquad
 \ddot y=\lambda q/2+BX+3cR+E,\qquad
 \dot q=bq-2\dot y+R .
$$

The marker operator is

$$
 R(t)=\frac14\sum_i h_i\int_0^t \frac{\exp[-(t-v)/T_i]}{T_i}y(v)\,dv,
 \qquad h_i>0,\quad\sum_i h_i=1.
$$

Thus a nonnegative $y$ gives a nonnegative $R$ bounded by a quarter of the running maximum of $y$. This includes $R=0$ and $R=y/4$. Write $P(t,v)=\exp(\int_v^t b)$ and $z=-q-2y$. The equation $\dot z=bz+2by-R$ gives

$$
 \mathcal Ly=\ddot y+\lambda y+\lambda\int_0^t P(t,v)b(v)y(v)\,dv
 = BX+3cR+E+\frac\lambda2\int_0^t P(t,v)R(v)\,dv .
$$

For an impulse at $v$, let $G(t,v)$ solve the left-hand equation with zero history, value zero and unit derivative at $v^+$. Put $r=t-v$. Until a first zero it is concave, so $0<G\le r$. Since $0<b<2.1=b_*$, the sum of $G$ and its memory integral without $\lambda$ is at most $(\exp(b_*r)-1)/b_*$. Integrating twice gives

$$
 G(t,v)\ge r-\lambda\frac{\exp(b_*r)-1-b_*r-(b_*r)^2/2}{b_*^3}>.57r
 \quad(0<r\le.8).
$$

The subtracted fraction divided by $r$ increases by its positive series. This rules out a first zero. Consequently the solution operators for $\mathcal L$ and for $\ddot X-s^2 X$ with zero initial data both have positive kernels. Insert $X=\cosh(st)+S*(R+u)$ in the right side, with $*$ the causal convolution. Iterating in $y$ gives a positive Volterra series for nonnegative external inputs and the seed. Convergence follows from bounded kernels on the finite interval, the marker operator's running supremum bound and the factorial from successive time integrations. The same construction applies to impulse responses by integrating the first impulse explicitly.

## Why faster switching increases this particular bend

First take $u=E=0$. Then $y,R\ge0$, $X\ge\cosh(st)$ and $\dot X\ge0$. In fact $\dot y>0$ for $t>0$. To check this, up to a putative first loss of monotonicity, $R\le y/4$, $\dot R\ge0$ and $z\ge0$ since $2b>1/4$. Differentiating the equation for $z$ gives

$$
 (\dot z)'=b\dot z+2b\dot y-\dot R+\dot b(z+2y).
$$

Here $\dot z(0)=0$ and $\dot b<0$. Thus $\mathcal L\dot y$ has the nonnegative terms $B\dot X+3c\dot R$ and an integral with integrand $\lambda P[\dot R-\dot b(z+2y)]/2$. The initial derivative of $\dot y$ equals $B>0$. The positive kernel precludes a zero.

For the same increasing input, replacing any $T_i$ by a smaller value increases the corresponding exponential average. This follows by writing it as the average of $y(t-T_i r)$ against $\exp(-r)dr$ for $r\ge0$, extending $y$ by zero to negative time. Apply the faster operator first to the slower solution and then iterate the positive equation for the difference. This proves the ordering, including the two limiting responses. Finite rates approach those limits by convergence of the averages for continuous histories with $y(0)=0$ and the uniform Volterra estimate.

## A bound that allows gravitational forcing

Fix $T\le.8$. For the zero-initial-data system let $w(v)$ be the response of $X(T)$ to a unit impulse in $E$ at $v$, holding $u$ fixed. Let $H(v)$ be the response to a unit impulse in $u$ holding $E$ fixed. Separating the direct part of $X$ gives

$$
 \begin{aligned}
 H(v)&=S(T-v)+B\int_v^T w(r)S(r-v)\,dr,\\
 X(T)&=\cosh(sT)+B\int_0^T w(r)\cosh(sr)\,dr
       +\int_0^T[H(v)u(v)+w(v)E(v)]\,dv.
 \end{aligned}
$$

The positive kernels give $w\ge0$ and $S(T-v)\le H(v)\le (1+B\int_0^T w)S(T-v)$. To bound $w$, apply the first impulse and write $r=t-v$, $m=\sup_{0<r\le T-v} y(v+r)/r$. This supremum is finite since $y(v+r)/r$ tends to one just after the impulse. Then $R(v+r)\le mr/4$. Use $S(r)\le1.15r$, $G\le r$, and bound the response terms on the right of $\mathcal Ly$ by

$$
 \left(B\frac{1.15(.8)^2}{2}+3c+\frac{\lambda}2
 \frac{\exp(2.1\cdot .8)-1}{2.1}\right)\frac{mr}{4}<8.5\,\frac{mr}{4}.
$$

It follows that $m\le1+8.5m(.8)^2/24$, hence $m<1.3$. Thus $w(v)\le1.15(1.3)(T-v)^3/24\le .04S(T-v)$.

The coefficient of $E$ in the endpoint formula is $w-dH/D$. Since $0\le w\le 2dH/D$, its absolute value is at most $dH/D$. The coefficient of $\sqrt\lambda M$ has magnitude $\sqrt\lambda H/D$. Let $J=B\int_0^T w$. Cauchy–Schwarz and $\|S\|_2=N(T)$ give

$$
 X(T)\ge\cosh(sT)+J-
 (1+J)\frac{\sqrt{d^2+\lambda}}{D}N(T)
 \left(\int_0^T(E^2+\lambda M^2)\,dt\right)^{1/2}.
$$

Since $0<\cosh(sT)-1<1$, the claimed bound follows. With zero response and freely chosen tides proportional to $(E,M)=(d,1)S(T-t)$, the Cauchy–Schwarz bound can be saturated. The [core wave equation](intrinsic.md) generally prevents choosing both traces at will.

## A counterexample to a broader claim

Hold the initial normal speed at zero, but give the material a tangential velocity potential $V(0)=0.27$ in [graph coordinates](extension.md), with initially zero coordinate density perturbation and unperturbed markers. Then $\theta(0)=-\lambda V(0)$ and $q(0)=-j(0)V(0)$. The positive comparison above no longer applies. [Two independent integrations](independent.py) give

| Single response time | $X$ at the first cutoff |
|---|---:|
| 0.01 | 1.12746879 |
| 0.1 | 1.12732456 |
| 1 | 1.12739711 |

The middle sample is smaller than both neighbors. In particular, shortening the response time from 1 to 0.1 lowers the amplitude here. No claim about a global optimum follows.
