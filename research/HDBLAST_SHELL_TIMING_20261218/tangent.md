# A supporting line for the conversion law

For $\Pi(t)=(1-e^{-2t}\cos(4t))/2$ let $t_*$ be the conversion time of the optimal single burst. The exact tangent
$$
 T(t)=\alpha+\beta t,\qquad
 \beta=\Pi'(t_*),\qquad \alpha=\Pi(t_*)-t_*\beta
$$
has positive coefficients and satisfies $\Pi(t)\le T(t)$ for **every $t\ge0$**. Equality holds only at $t_*$. Replacing $\Pi$ by $T$ preserves both the unique maximizing radius and the maximum visible density of a single burst.

## Parameters and enclosures

Use $c=9/8$, $p=1/b\in[1/6,1/2]$ and
$$
 H=\sqrt{c^2-1-p^2+8p^4},\qquad
 Y=\frac4{c+H},\qquad
 \eta(p)=\int_{1/6}^p\frac{du}{\sqrt{(c+Yu^4)^2-1-u^2}}.
$$
Write $J(p)=Y\Pi(\eta(p))/1296$. The single-burst certificate places the unique maximizer $p_*$ in $1/2.26522182559<p_*<1/2.26522182557$. Enclosing $t_*=\eta(p_*)$ on this entire interval and using $\Pi'(t)=e^{-2t}(\cos4t+2\sin4t)$ gives

| Quantity | Lower bound | Upper bound |
|---|---:|---:|
| $t_*$ | 0.572435106447 | 0.572435106461 |
| $\alpha$ | 0.450598530993 | 0.450598531055 |
| $\beta$ | 0.269383705803 | 0.269383705875 |

The exact coefficients defined by $t_*$ are used throughout. The decimals enclose them and need not define a tangent themselves.

## Why the line bounds every nonnegative time

We have $\Pi''(t)=e^{-2t}(6\cos4t-8\sin4t)$. Put $t_0=\arctan(3/4)/4$. The first two nonnegative zeros are $t_0$ and $t_0+\pi/4$. Since $3<\pi<4$,
$$
 0<t_0<1/2<t_*<3/4<t_0+\pi/4.
$$
On $[t_0,3/4]$ the function is strictly concave, so the tangent lies above it except at contact. On $[0,t_0]$, $\Pi-T$ is convex and strictly negative at both endpoints, using $\alpha>0$ at zero. For $t\ge3/4$,
$$
 \Pi(t)\le(1+e^{-3/2})/2 < 5/8 < T(3/4)\le T(t).
$$
The first four terms of the exponential series give $e^{3/2}>4$. The coefficient enclosures give the remaining strict inequality.

## The maximizing radius stays fixed

Let $L(p)=YT(\eta(p))/1296$. The contact identities imply $L(p_*)=J(p_*)$ and $L'(p_*)=J'(p_*)=0$. Stationarity follows analytically and is independent of the widths of the numerical enclosures. For derivatives in $p$,
$$
 1296L'=Y'T(\eta)+\beta Y\eta',\qquad
 1296L''=Y''T(\eta)+\beta(2Y'\eta'+Y\eta'').
$$

The interval calculation gives the following bounds over whole regions.

| Interval in $p$ | Quantity | Lower bound | Subintervals |
|---|---|---:|---:|
| $[1/6,0.43]$ | $L'$ | 0.000008518 | 17 |
| $[0.43,0.45]$ | $-L''$ | 0.003475216 | 1 |
| $[0.45,1/2]$ | $-L'$ | 0.000008487 | 6 |

In particular $L'$ strictly decreases through its zero at $p_*$ in the middle region. The outer derivative signs exclude all other maxima. This certifies $L(p)\le J(p_*)$ throughout the single-burst family. Applying the line to multiple arrivals also requires a separate comparison for their dynamics.

## Reproduction

Run `python3 -I -B tangent.py` with [tangent.py](tangent.py) and [visible_bound.py](visible_bound.py) in the same directory. The program first replays the original maximum certificate. It uses the same interval operations and the same positive eight-node panel quadrature for $\eta$ and its partial integrals. It uses 256 panels for the coefficients and 16 for derivative signs.

In detail, write $f(u,Y)=((c+Yu^4)^2-1-u^2)^{-1/2}$ and $A_j=\int_{1/6}^p\partial_Y^j f(u,Y)\,du$. At the upper endpoint,
$$
 \eta'=f+A_1Y',\qquad
 \eta''=f_u+2f_Y\,Y'+A_2(Y')^2+A_1Y''.
$$
On complex disks of radius $1/32$ about each real integration point the three integrands for $j=0,1,2$ have bounds $M_j=5,10,100$. The imported checker verifies the bounds by enclosing the real part of the radicand above $1/20$. Each panel integrates degree seven exactly with positive weights. Its half-width is at most $1/(6n)$ for $n$ panels. Cauchy's estimate on the degree-seven Taylor remainder gives a total error bounded by $(2M_j/3)q^8/(1-q)$, $q=16/(3n)$. Every parameter box uses interval-valued nodes and the full remainder. No fit of the yield as a function of radius enters this verification.
