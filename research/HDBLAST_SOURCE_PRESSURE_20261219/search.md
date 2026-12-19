# Searching over all turn times

[Overview](README.md) · [Turn ordering](reduction.md) · [Source-clock program](window.cpp) · [Independent solution](independent.md) · [Results](cases.csv)

The [analytical comparison](value.md) reduces the optimum to a search over the turn age $r\in[s,t_1]$. It allows a schedule that turns before the light goes out. The following procedure bounds the objective between sampled turns without assuming that it has a single peak.

## Source as the clock

In [the spherical equations](../HDBLAST_LATE_RECEPTION_20261219/radial.md) take $u$ as independent variable, $t$ the receiver age on each ray, $z=1/a$ and $Y=a^4\mathscr R$. Use $e=1.8$, $B=9/8$, $A=\sqrt{1+e^2}$, $C=2A-1/A$ and
$$
 b=A-2e\Sigma,\quad \mu=e^2(A^2-b^2),\quad
 H=\sqrt{(B+Yz^4)^2-1-z^2+\mu z^4},\quad x=B+Yz^4+H .
$$
For pressure $p_e$ and zero-power floor $p_0=\Sigma(C/b-1)/3$, the source power per proper area is $J=3b(p_e-p_0)/e$. Let $L=2eb^2(A-b)(4b-C)$ and $\alpha=4e^3b^2J/L$. Primes here refer to $u$. The program advances
$$
 \Sigma'=-J,\quad z'=-Hx/b,\quad Y'=2e^3bJ/x,\quad t'=N=x/(zb),\quad \xi'=\alpha/b .
$$
On the two ramps $p_e$ is a linear function of $u$. At zero power set $p_e=p_0$, and when saturated set $p_e=\Sigma$. Within the exposure integrate $\Phi'=z^4Y'$ for flux, $A_h'=zY'$ for incident energy per solid angle and $A_w'=HNzY$ for work. Both faces contribute. Check $\Delta(zY)=A_h-A_w$. All window integrals start at zero at opening, whereas $Y$ includes the common early history. A ratio of final $Y$ values is distinct from a ratio of window increments.

Initial data are $\mu=8$, $z=0.40539201703575862$, $Y=t=\xi=0$. The shared part ends at $u_*=0.50490940702548449$. The [independent program](independent.py) instead determines the cut by propagating the returning signal. The search uses RK4 with step doubling and Richardson extrapolation. Common source steps are at most $1/512$. Subsequent trial steps are at most $\min(1,12/N)/n$ using the current clock rate. Solve for wall ages and pressure contacts with bracketed interpolation followed by bisection, reintegrating from the last accepted point. No interpolation across a pressure switch is needed.

## Two bounds for each interval

For $l\le r\le h$ the earlier turn gives the higher arriving fraction, $\alpha_l\ge\alpha_r\ge\alpha_h$, and the lower power cap $E_l\le E_r\le E_h$, where $E=Lz^5/(2x^2)$. This is the unweighted flux problem. Use dots for wall time, $k=z/x$ and $m=\xi_l-\xi_h$. By the [order proof](reduction.md),
$$
 \dot m=\alpha_l k_l-\alpha_h k_h\ge(\alpha_l-\alpha_h)k_h\ge0,\qquad
 0\le\log(E_h/E_l)\le2.54m .
$$
Put $m_i=m(t_i)$. For every interior turn the integrated flux obeys
$$
 \Phi_r\le\int_{t_1}^{t_2}\alpha_l E_h\,dt
 \le\min\left\{e^{2.54m_2}\Phi_l,\quad
 \Phi_h+\frac{E_h(t_1)}{k_h(t_1)}(m_2-m_1)\right\}.
$$
For the second bound subtract $\Phi_h$ and use that $E_h/k_h=Lz^4/(2x)$ decreases. The mass-dependent $L$ is nonincreasing, $z$ decreases and $x$ increases. Evaluate the true histories separately. The mixed integrand only bounds the search.

Bisect the interval with largest upper estimate until it is within the requested tolerance of the best sampled value in units of uninterrupted flux. A local refinement can improve the witness without lowering any interval upper estimate. The proof does not require this refinement. The numerical gap refers to the search only. Floating-point integration, roundoff and input uncertainty are outside it.

## Numerical inversion

For $t_1=3.671418026706$, $t_2=t_1+1$, the reference mean is about $8.39788543331\,10^{-7}$. The earlier target ratio is 1.0568242627433. The [strict increase theorem](value.md) allows a bracket from two searches at resolution 512 and relative tolerance $10^{-9}$.

| Rate | Quantity compared | Ratio |
|---:|---|---:|
| 1.2203932 | Global upper estimate | 1.056824261037 |
| 1.2203934 | Attained estimate | 1.056824263594 |

The [independent stationary switch](match.md) gives a compatible estimate near 1.22039335. Use **1.22039** for interpretation. The decimal bracket is numerical evidence without certified ODE error bounds. The analytical threshold concerns the pressure constraint alone.
