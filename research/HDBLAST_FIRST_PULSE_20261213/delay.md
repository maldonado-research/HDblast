# How fast can the two electric impulses disappear?

Use the [first amplification hypotheses](relative.md) and the [energy balance](masswork.md). Let $\tau$ be the first crossing of accumulated drive $10^{-7}$. The vector $A(\eta)=\int_0^\eta y\,d\eta'$ contains the two electric impulses measured from contact.

**For every seed split, the two impulses cannot both return to zero in the next 30,000 units of conformal time after $\tau$.** This also covers crossings later than the earlier deadline of 450,000. For the two finer input files the guarantee extends to 37,000. For the pure short seed the [earlier argument](masswork.md) already excludes a simultaneous reset for at least 134,000 units after crossing. These statements concern the integral of the electric field. They permit a field reversal and say nothing about permanent particle production.

| Time since $\tau$, up to and including | Lower bound on $\lvert A(\eta)\rvert/\lvert A(\tau)\rvert$ throughout |
|---:|---:|
| 6,000 | 25% |
| 11,000 | 15% |
| 20,000 | 5% |
| 28,000 | 0.5% |
| 30,000 | Strictly positive |
| 37,000, finer files only | Strictly positive |

The comparison below uses an energy ceiling that decreases with the remaining magnetic amplitude. This gives a longer exclusion than using a single maximum speed for the return.

## 1. A peak at or after crossing

Take any terminal time $T$ from $\tau$ through the appropriate deadline. Then $T\le577000$ because the [growth calculation](onset.py) gives $\tau\le547000$ for all files and $\tau\le533000$ for the two files at resolution 16384. This lies within the proper-time domain. Define
$$
 B=\tfrac12 x\cdot c^{-1}x,\quad P=\max_{[0,T]}B,\qquad r=\sqrt{B/P}.
$$
Here $B$ denotes the weighted magnetic quantity from the mass-work calculation. Since $B'=x\cdot y>0$ from 20000 through $\tau$, the [work bound](window.md) gives
$$
 8.74\times10^{-16}<P_s(\tau)
 \le4.5\times10^{-15}\cdot851\cdot3.85\times10^{-18}+1.87 B(\tau).
$$
Thus $P\ge B(\tau)>4.67\times10^{-16}$. Before 20000 the [initial field bound](onset.md) gives $B\le(3.85\times10^{-18})^2/(2\cdot1.4\times10^{-9})$. There is a time $t_p\in[\tau,T]$ with $r(t_p)=1$, even if the waves oscillate later.

## 2. A speed bound that depends on the amplitude

The integrated mass estimate gives $S=\max_{[0,T]}Q_+<2P$ and, for all $t\le T$,
$$
 [Q_+(0)+\mathcal M(t)]/P
 \le (2\times10^{-28}+1.4\times10^{-11}\sqrt{2P})/P+2(1.9\times10^{-6})<.00093 .
$$
Extending the [same scalar knot enclosures](masswork.py) through 577000 gives downward variation of $g$ below .01265 on all four inputs and below .0016 on the two finer inputs. The sum includes the entire last segment intersecting the deadline. Applying the energy identity at each time while keeping the **same** peak $P$ gives
$$
 Q_+(t)/P\le 1.87r(t)^2+b,
 \qquad b=.0136\ \text{for all inputs},\qquad b=.0026\ \text{for the finer inputs}.
$$
Indeed the signed term $-\int_0^t B\,dg$ is at most $P$ times the downward variation. Since $\sqrt B$ is a weighted norm of $x$ and $x'=cy$, almost everywhere
$$
 |r'|\le\sqrt{c_{12}/(2P)}\,|y|\le
 \sqrt{(5.65\times10^{-9}/.96)(1.87r^2+b)} .
$$
Apply the chain rule to an antiderivative of the reciprocal of this upper speed. If $r(T)\le h<1$, then
$$
 T-\tau\ge T-t_p\ge
 \int_h^1 \frac{du}{\sqrt{(5.65\times10^{-9}/.96)(1.87u^2+b)}} .
$$
Monotone motion is unnecessary. The [checker](delay.py) uses 4096 equal subintervals with the smaller endpoint value of the integrand on each, rounded down with integer square roots. For $h=10^{-5}$ the integral exceeds 30077 for all inputs and 37929 on the finer inputs.

## 3. Return to the original magnetic seed

Writing $z=\sqrt{B(0)/P}<.000003$ and using $x=x_0+cA$, the triangle inequality for the norm of $c^{1/2}A$ gives
$$
 \frac{|A(T)|}{|A(\tau)|}\ge
 \sqrt{\frac{c_3}{c_{12}}}\frac{r(T)-z}{1+z}
 =\frac{r(T)-z}{2(1+z)}
$$
when $r(T)>z$. The denominator is positive by $B(\tau)>B(0)$. Taking $h=.501,.301,.101,.011,.00001$ in the integral excludes $r(T)\le h$ through the corresponding deadlines and yields the table. The two grid sizes specify different archived inputs. A stronger bound on the finer files alone is insufficient to show convergence.
