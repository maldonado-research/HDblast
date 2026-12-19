# A separate momentum-space check of the normal force

[Study](README.md) · [Calculation](angular_check.py)

Take the proposed thermal channels of a free real scalar with three-sphere harmonics, radius $eR=1.8R$ and temperature $T_*$ at first return. Use $X=RT_*$, $\epsilon=N G_5 T_*^3=0.01$ for $N$ species, $f_*=0.17837454171008$ and $K_0=\epsilon/(18e^3 f_* X)$. Normalize the required outward energy current to one. Assume each outgoing channel can be attenuated independently up to its thermal occupation. The minimum loss of normal momentum occurs when the smallest angles are used first. Moving any equal amount of energy to a more radial available ray increases the normal force.

## Integrating along the normal

For harmonic $n=\ell+1$ of multiplicity $n^2$, put $a_n=\sqrt{n^2-1}/(eX)$. Change the frequency variable $x=\omega/T_*$ to outward normal momentum $q=\sqrt{x^2-a_n^2}$ in the same units. The normal velocity is $q/x$ and $x\,dx=q\,dq$. For a cutoff $\sin\theta\le\eta$, the lower integration endpoint is $q_n=a_n\sqrt{1-\eta^2}/\eta$. The energy and the shortfall in normal force in units of the required power are therefore
$$
 \begin{pmatrix}F\\ \Delta\end{pmatrix}
 =\frac{K_0}{\pi^2/6}\sum_{n=1}^{\infty}n^2
 \int_{q_n}^{\infty}\frac{q\,dq}{\exp(x)-1}
 \begin{pmatrix}1\\ a_n^2/[x(x+q)]\end{pmatrix},
 \qquad x=\sqrt{a_n^2+q^2}.
$$
The second component uses $1-q/x$ in a form that avoids subtracting nearly equal quantities. The radial mode $n=1$ contributes exactly $(K_0,0)$. For $K_0<1<F(1)$ solve $F(\eta)=1$ and divide $\Delta$ by $F$. This calculation sums the harmonics directly and integrates both components on the same normal momentum nodes.

| $X$ | All-angle capacity $F(1)$ | Limiting sine $\eta$ | Minimum force deficit $\Delta/F$ |
|---:|---:|---:|---:|
| 10 | 1.571373 | 0.86010347 | 0.26565529 |
| 30 | 14.136722 | 0.41353807 | 0.05297827 |
| 100 | 157.067582 | 0.18533308 | 0.01036797 |
| 300 | 1413.602619 | 0.08910086 | 0.00238501 |

Run **python3 -IB angular_check.py** with NumPy and SciPy. The two calculations use composite Gauss–Legendre quadrature of orders 20 and 32 with respective cutoffs $L=60$ and 75. Retain modes with $a_n\le\eta L$ and integrate up to $q_n+L$. All omitted points have $x\ge L$. At fixed $x$ the mode count including multiplicity is at most $(1+eX)^3x^3$ for $x\ge1$. Thus the omitted part in either component is bounded by
$$
 \frac{K_0(1+eX)^3}{\pi^2/6}
 \frac{\exp(-L)}{1-\exp(-L)}
 (L^4+4L^3+12L^2+24L+24)<10^{-16}
$$
for these examples. The largest change under refinement, divided by the larger of one and the magnitude of each entry, was below $10^{-14}$. This tail estimate does not cover quadrature or roundoff. The calculation concerns local outgoing energy and normal momentum. Propagation of oblique rays to the moving wall would require a separate transport model.
