# Optimal absorption with radiation already on the wall

Consider two identical retained interiors, a constant potential $V$ and a radiation fluid $R\ge0$ of pressure $R/3$. The starting density $R_0$ may be positive. Put

$$
 B=1+V,\quad k=a^{-2},\quad C=1+k,\quad
 \sigma=B+R,\quad u=\mu/a^4,\quad H^2=\sigma^2+u-C.
$$

Assume $B>\sqrt{C_0}$, $\mu\ge0$ and the expanding root. In proper time the junction laws in units $\kappa_5^2=6$ are

$$
 \dot R=-4HR+2J,\qquad
 \dot\mu=-4a^4(HP_n+\sigma J),\qquad
 \dot H=k-4\sigma R-2u-2P_n .
$$

The last equation follows by differentiating the constraint. Allow either sign of $J$, with $P_n\ge |J|$. We use absolutely continuous states and integrable wall stresses. In particular $H^2-R^2=B^2-C+2BR+u>0$, so $H>R$ and the change to $N=\log(a/a_0)$ is regular.

## The sharp bound at a specified radius

Let $T=\log(a_f/a_0)>0$. The superscript $f$ denotes the free evolution with $J=P_n=0$. Starting at zero it has

$$
 R^f(N)=R_0e^{-4N},\qquad
 u^f(N)=u_0e^{-4N},\qquad
 H^f(N)=\sqrt{(B+R^f)^2+u^f-C(N)}.
$$

Set $x=H+\sigma$, $q=R+u/(2x)=(x+C/x)/2-B$ and $F=k-4xq$. Then the least upper bound supplied by the wall equations is

$$
 \boxed{\displaystyle R(T)\le e^{-4T}
 \left(R_0+\frac{u_0}{2x_*}\right),\qquad
 x_*=\min_{0\le N\le T} x^f(N).}
$$

The gain over the diluted initial radiation is the second term. To approach the bound, wait without flux to the minimum, absorb the remaining mass in a short incoming null pulse, and then let the radiation dilute. This optimizes the density at fixed final radius. It does not impose a finite flux limit, specify an emitter, or prove existence of a global bulk solution realizing the optimal control.

The switch is simple to find. Direct substitution gives

$$
 \dot x=F-2(P_n-J),\qquad
 F=2(B^2-1)-k-2(x-B)^2 .
$$

Along a free arc, $\dot F+4(x-B)F=2Hk>0$. Hence $x^f$ reaches its minimum at the first zero of $F^f$ if it starts negative and crosses zero. Otherwise use the initial endpoint if $F^f(0)\ge0$ or the final endpoint if $F^f(T)\le0$. At an interior minimum the radius satisfies

$$
 a_*^2=2\mu_0+4a_0^4 R_0 x_* .
$$

This exceeds the square of the initial-mass vacuum photon radius $\sqrt{2\mu_0}$ whenever $R_0>0$.

## Why signed exchanges cannot improve the result

At any point $s$ of an actual trajectory, consider the free continuation from that state to a later log radius $\tau\in[s,T]$. Denote its values by $R_\tau,H_\tau,x_\tau$. Define

$$
 W(s)=\max_{s\le\tau\le T} e^{-4(T-\tau)}
 \left[\tfrac12(x_\tau+C(\tau)/x_\tau)-B\right].
$$

The expression maximized is exactly $e^{-4(T-s)}[R(s)+u(s)/(2x_\tau)]$ by free dilution. A minimizer of $x_\tau$ therefore maximizes the expression even when $u(s)=0$. In particular $W(0)$ is the proposed ceiling and $W(T)=q(T)\ge R(T)$. It remains to show that $W$ cannot increase.

At fixed $s$ abbreviate the actual state by $R,H,k$. With $z=e^{-4(\tau-s)}$ the free map is

$$
 R_\tau=zR,\qquad
 H_\tau^2=B^2-1-k(\tau)
  +z\big[H^2-(B^2-1)+k-R^2\big]+z^2R^2 .
$$

Differentiate $x_\tau=B+zR+H_\tau$ with respect to the starting point $s$, keeping $\tau$ fixed. The free part of this derivative vanishes by composition of free evolutions. The actual derivatives in $s$ differ from the free derivatives of $R,H$ by $2J/H,-2P_n/H$, respectively. Thus

$$
 \frac{d x_\tau}{ds}
 =\frac{2z}{H H_\tau}\Big([H_\tau-(1-z)R]J-H P_n\Big).
$$

Choose a minimizing $\tau$ at the point $s$. The inequality $x_\tau\le x(s)$ gives $H_\tau-(1-z)R\le H$. Positivity of $H_\tau$ and $H>R$ give $H_\tau-(1-z)R>-H$. The derivative is nonpositive for either sign of $J$. The derivative of the bracket defining $W$ with respect to $x_\tau$ is $(1-C(\tau)/x_\tau^2)/2>0$.

For precision at a changing maximizing time, $W$ is absolutely continuous. Set $\tau=s+v(T-s)$, $0\le v\le1$. The free map and the objective have uniformly bounded first derivatives on a neighborhood of the compact trajectory, since $H_\tau$ stays bounded away from zero. Taking a maximum over $v$ preserves the common continuity estimate in $s$ and the state. At almost every interior $s$, the derivatives of the state and $W$ exist. For $\delta>0$ small the chosen $\tau$ is admissible at $s-\delta$ as well. Bound $W(s)-W(s-\delta)$ from above by the change in that same fixed-$\tau$ objective, divide by $\delta$ and take the left limit. This gives $W'(s)\le0$ even when $\tau=s$. Integration proves the result.

## Sharpness and the physical density

Take a smooth nonincreasing mass profile dropping from $\mu_0$ to zero over a log-radius interval of width $\varepsilon$ containing the switch. Use a one-sided interval for an endpoint switch. Setting

$$
 J=P_n=-\frac{H}{4a^4x}\frac{d\mu}{dN},\qquad
 \frac{dR}{dN}=-4R-\frac{1}{2a^4x}\frac{d\mu}{dN}
$$

keeps $R$ nonnegative and bounded uniformly in the pulse width since $x\ge B$ and the total mass drop is fixed. Take $H$ from the constraint. The equation $dx/dN=F/H$ now has a bounded right side independent of the peak flux. Thus $x$ changes by $O(\varepsilon)$ through the pulse. At its end $u=0$, so $R=q$ there. Subsequent free dilution gives the displayed ceiling in the limit.

At an interior minimum, $F=0$ on the free path at the switch. Thus $F=O(\varepsilon)$ throughout the pulse and $x$ differs from $x_*$ by $O(\varepsilon^2)$. For fixed $x_*$ the derivative of $e^{-4(T-N)}q(x_*,N)$ is $-e^{-4(T-N)}F(x_*,N)/x_*$. It vanishes at the switch as well. The density deficit is therefore $O(\varepsilon^2)$ in this case.

The physical density obeys a separate peak bound. In fact

$$
 \dot q=-\left(2H-\frac ux\right)
 \left(2q+\frac{P_n-J}{x}\right)-\frac{uk}{2x^2}\le0
$$

because $2H-u/x=(x^2-C)/x>0$. Hence $R(T)-R_0\le u_0/(2x_0)$. A pulse at the start approaches this bound as $T\downarrow0$. The optimum at a later prescribed radius can instead involve waiting.

## Numerical check

Run the following in this directory with the Python standard library.

~~~sh
python3 -I -B warm.py
~~~

[The script](warm.py) takes $a_0=2$, $a_f=6$, $\mu_0=8$ and $V=R_0=1/8$. The photon radius is $4$ while the optimum is about $5.38395634$. Bisection and a scan of 20,001 possible single-pulse times agree on the ceiling within $10^{-11}$.

| Absorption radius | Final radiation density |
|---:|---:|
| 2 | 0.002977827906 |
| 4 | 0.003431133200 |
| 5.38395634 | 0.003444448414 |
| 6 | 0.003443677710 |

For finite pulses the test integrates $R,H$ by fourth-order Runge–Kutta with a quintic mass profile, checks the final Friedmann constraint and repeats with half as many steps. Halving the pulse width from 0.1 to 0.05 in $N$ reduces the deficit from about $2.91\times10^{-8}$ to $7.27\times10^{-9}$. These are floating-point checks. The differential argument supplies the bound for arbitrary signed histories.
