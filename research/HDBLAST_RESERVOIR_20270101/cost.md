# What does a quieter initial velocity cost?

[Study](README.md) · [Velocity coupling](model.md) · [Projection](transfer.py) · [Checks](cost.py)

The preparation can correlate the field differently with each bath frequency. In the fixed example below, allowing this freedom lowers the minimum excess energy from **81.99 to 65.58** per real mode in the model's Hamiltonian units. At that minimum the initial field and velocity still have a large covariance determinant. Requiring a determinant at most two raises the cost to **6410.03**. The optimum depends on which quantity the preparation must control.

## A canonical preparation

Use the expanding velocity model with $s=x^{-3/2}$, $s_0=X^{-3/2}$, $h=3/2$, $\kappa=1/(H\tau)>h$, $\lambda=\kappa-h$, $g_j=(10/H,0.05/H)_j$ and $G=\sum_j g_j$. The bath frequencies $\nu>0$ and temperatures $\Theta_j$ are in Hubble units. Below, $\int_\Sigma$ denotes summing both branches and integrating $d\nu$. Define

$$
 c_j^2(\nu)=\frac{2g_j\kappa^2\nu^2}
 {\pi(\nu^2+h^2)(\nu^2+\lambda^2)},\qquad
 r_j(\nu)=\frac{1}{\nu}\coth\frac{\nu}{2\Theta_j},\qquad
 D=\frac{1+X^2}{X^3}.
$$

At zero temperature use $r_j=1/\nu$. With commutators normalized to $2i$, $r_j$ is the free oscillator coordinate variance density. Start with independent field and bath states and retain their coordinates $y_0,Q_j(\nu)$. Apply a simultaneous momentum shift with real profile $a_j(\nu)$,

$$
 P_y\longmapsto P_y+s_0\int_\Sigma a_j c_j Q_j,\qquad
 p_j(\nu)\longmapsto p_j(\nu)+s_0 a_j(\nu)c_j(\nu)y_0 .
$$

These shifts are derivatives of the same coordinate function $s_0 y_0\int_\Sigma a_jc_j Q_j$. Thus the transformation is canonical. Shifting the field momentum alone would change its commutator with the bath momenta. This calculation admits $0\le a_j\le1$ and only this class of preparations, with the specified free input states.

The physical velocity satisfies $s_0 y'_0=P_y^{\rm shifted}/s_0-\int_\Sigma c_j Q_j$. The additional variance of the scaled velocity is

$$
 W=\int_\Sigma c_j^2 r_j(1-a_j)^2 .
$$

The unscaled velocity gains $X^3 W$. The symmetrized covariance of $(s_0 y_0,s_0 y'_0)$ is

$$
 V=\begin{pmatrix}D&-1/X\\-1/X&X+W\end{pmatrix},
 \qquad \det V=1+D W .
$$

This determinant refers to the kinetic pair. Using the shifted canonical momentum divided by $s_0$ in place of the scaled velocity would replace $W$ by $\int_\Sigma c_j^2 r_j a_j^2$. The two pairs have the same commutator but different correlations with the reservoir.

## The minimum and the constraint

Relative to the uncoupled product energy, the excess in the instantaneous coupled Hamiltonian is

$$
 E=\frac12\int_\Sigma c_j^2\big[r_j(1-a_j)^2+D a_j^2\big].
$$

The two terms come from the field kinetic energy and the shift of the bath momenta. This difference is a preparation cost for a closed protocol starting at that reference energy. It leaves the time, apparatus, and efficiency of preparing these correlations unspecified.

For comparison, a common constant $a$ gives $W=(1-a)^2 W_0$ with $W_0=\int_\Sigma c_j^2 r_j$. Since $\int_\Sigma c_j^2=G\kappa$, eliminating $a$ gives the nonlinear curve

$$
 E_{\rm common}(W)=\frac12\left[W+D G\kappa
 \left(1-\sqrt{W/W_0}\right)^2\right],\qquad 0\le W\le W_0 .
$$

For independent choices at each frequency, minimize $E+\mu(W-W_{\rm target})/2$ and put $m=1+\mu$. Completing the square for $m\ge0$ gives

$$
 \boxed{a_j^{(m)}=\frac{m r_j}{D+m r_j}},\qquad
 W(m)=\int_\Sigma c_j^2 r_j\frac{D^2}{(D+m r_j)^2}.
$$

At fixed $W=W(m)$ every other profile costs an additional $\int_\Sigma c_j^2(D+m r_j)(a_j-a_j^{(m)})^2/2$. The unconstrained minimum uses $m=1$ and equals $\int_\Sigma c_j^2 D r_j/(D+r_j)/2$. For a common constant the minimum instead occurs at $a=W_0/(W_0+D G\kappa)$.

A determinant bound $\det V\le L$ sets $W_{\rm target}=(L-1)/D$. A bound on the extra variance of $y'_0$ sets $W_{\rm target}$ to that bound divided by $X^3$. If $W(1)$ fits the bound, use $m=1$. For a tighter positive bound there is a unique $m>1$ because $W$ decreases continuously to zero. An equality constraint can also select $0\le m<1$. At $W=0$ one must take $a_j=1$ almost everywhere and pay $D G\kappa/2$. A determinant below one is impossible. Along the interior of the optimal curve,

$$
 \frac{d E_{\min}}{dW}=\frac{1-m}{2},\qquad
 \frac{d E_{\min}}{d(\det V)}=\frac{1-m}{2D}.
$$

Thus the cost is convex and its marginal increase diverges as the velocity approaches the free preparation, even though the endpoint cost is finite.

## The late field

Let $A,b_n$ be the terms returned by the [adjoint projection](transfer.py), indexed by even $n\ge0$ with powers of $X$ included. Put

$$
 B=\sum_n b_n,\qquad I(\nu)=\sum_n\frac{(n+2h)b_n}{n+h-i\nu},
 \qquad A_a=A-\int_\Sigma c_j^2 a_j\frac{\operatorname{Im}I(\nu)}{\nu}.
$$

The momentum shift adds $s_0 a_j c_j y_0\sin(\nu u)/\nu$ to each free oscillator history. Projecting this term gives the correction in $A_a$. For a common $a$ this reduces to $A-aG\sum_n b_n/(1+n/\kappa)$. Integration by parts of the remaining force gives a boundary term which combines with the initial velocity to leave $a_j B-I(\nu)$ for the oscillator amplitude. Consequently the late variance is

$$
 S=(A_a-X^2B)^2+X^2 A_a^2+
 X^3\int_\Sigma c_j^2 r_j|I(\nu)-a_j B|^2.
$$

For $H=.282$, $\tau=.00343$, $X=2$, $\Theta_{\rm bulk}=0$, $\Theta_{\rm hot}=72$, the numbers below keep the background fixed. The cost optimization places no constraint on $S$.

| Preparation | $m$ | Initial $\det V$ | $E$ | Late $S$ |
|---|---:|---:|---:|---:|
| Independent input, $a=0$ | 0 | 104.2284 | 82.5827 | 4.720533 |
| Best constant, $a=0.0071213$ | — | 102.7634 | 81.9946 | 4.659924 |
| Best frequency profile | 1 | 75.2943 | 65.5767 | 2.232969 |
| Determinant cap 10 | 263.746 | 10 | 2043.0281 | 0.625463 |
| Determinant cap 2 | 2186.23 | 2 | 6410.0280 | 0.769838 |
| Determinant cap 1.1 | 10826 | 1.1 | 9377.7252 | 0.815705 |
| Determinant cap 1.01 | 43966.8 | 1.01 | 10705.0573 | 0.828257 |
| Free initial velocity, $a=1$ | $\infty$ | 1 | 11513.9343 | 0.832983 |

## Continuum limits and checks

For fixed positive $h,\lambda$ the low-frequency factor $c_j^2=O(\nu^2)$ makes $c_j^2 r_j$ integrable even for a warm bath. At high frequency $r_j\sim1/\nu$ and $c_j^2\sim 2g_j\kappa^2/(\pi\nu^2)$. At any finite $m>0$ the optimal shear decays as $m/(D\nu)$. The approach to $a=1$ as $m$ increases is pointwise and nonuniform in frequency. The band between the fixed bath scales and $\nu\sim m/D$ contributes a logarithm,

$$
 W(m)=\frac{2G\kappa^2D^2}{\pi m^2}\,[\log m+O(1)]\qquad (m\to\infty).
$$

A fixed finite frequency cutoff eventually misses this behavior. A separate issue arises when the memory time goes to zero. Hold $H,X$ and temperatures fixed as $\kappa\to\infty$. In the widening band above fixed scales and below $\kappa$, the unconstrained minimum has energy density approaching $G/(\pi\nu)$. The remaining high-frequency tail beyond $\kappa$ contributes only $O(1)$, so

$$
 E_{\min}(m=1)=\frac{G}{\pi}\log\kappa+O(1),\qquad
 E(W=0)=\frac{D G\kappa}{2}.
$$

Even with freely chosen frequency profiles in this class the ideal zero-memory limit has divergent preparation cost. These excess energies are differences per real mode. The bare oscillator zero-point energy, the point force variance, and the total cost after summing over spatial modes require separate regulation. Nothing in this optimization ensures that a local apparatus can address every oscillator frequency.

Run `python3 -IB cost.py`. The script compares adaptive quadrature, split at the bath and preparation scales, with a composite Gaussian rule extending to infinity. It checks four constant profiles against the common-shear projection, solves the determinant constraints, and checks the computed cost derivative by finite differences. A separate calculation on a logarithmic frequency grid tests both logarithmic slopes above.
