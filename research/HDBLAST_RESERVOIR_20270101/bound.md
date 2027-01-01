# How quiet can the field be and still supply the required power?

[Study](README.md) · [Calibration](scales.md) · [Preparations](cost.md) · [No energy cap](bound.py) · [Energy caps](budget.py) · [Table](budget.csv)

At the minimum length set by the two geometric tests for $\tau=.00343$, consider $X=2$. Use the crossing values $H=.28194721$, $\Theta_2=44.20436$ and required variance $S_*=1.25917446$. How small can the initial determinant $\Delta$ be while $S\ge S_*$?

**Result for the specified canonical shifts.** A single shift fraction for all frequencies has minimum $\Delta\simeq17.5981$. Independent shift fractions can lower the minimum to **4.19085** at an excess energy of about **11,494**. Limiting the excess to 100 raises the minimum to **54.1341** even with frequency-dependent preparation. The energy unit is $H_{\rm phys}/2$ per real mode. These prices depend on the specified reference state. No bound on the actual energy supply of a brane has been assumed.

This is a constrained optimization at **one fixed length and pivot**. A different length changes the target, temperature and trajectory point. The result covers neither arbitrary squeezed inputs nor arbitrary interactions.

## Reduce the projection to one moment and a norm

Use the notation of [the cost calculation](cost.md), $w_j(\nu)=1-a_j(\nu)$ with $0\le w_j\le1$. Write $\langle f\rangle=\int_\Sigma c_j^2 r_j f_j$ and $\|w\|^2=\langle w^2\rangle=W$. With $\beta=1+X^2$, $D=\beta/X^3$,

$$
 \Delta=1+D W,\qquad
 E=\tfrac12\left\langle w^2+\frac{D}{r}(1-w)^2\right\rangle .
$$

Define $A_1=A-G C$ from the [common-shift projection](model.md), $S_1=S(w=0)=.79986130$, and

$$
 k_j=\frac{\operatorname{Im} I}{\nu r_j},\quad C_0=X^3 B^2,\qquad
 l_j=2(\beta A_1-X^2B) k_j-2X^3B(B-\operatorname{Re} I).
$$

Here $k_j$ is a weight function, unrelated to cosmological wavenumber. Expanding the squares gives

$$
 S(w)=S_1+\langle l w\rangle+\beta\langle k w\rangle^2+C_0 W.
$$

The only coupling across frequencies beyond the norm is the square of one scalar moment. This structure makes a global test possible even though maximizing $S$ is a convex maximization problem.

## A sufficient condition for the global optimum

Choose $\mu+C_0>0$, $q\ge0$ and set $L_j=\mu+q(1+D/r_j)>0$. Consider

$$
 F(w)=S(w)-(\mu+C_0)W-2q E.
$$

For a variation $v$, its quadratic term is $\beta\langle k v\rangle^2-\langle L v^2\rangle$. Weighted Cauchy–Schwarz makes this strictly negative for every nonzero variation when

$$
 \mathcal C=\beta\left\langle k^2/L\right\rangle<1.
$$

Under this condition $F$ is strictly concave. The following clipped profile maximizes it if the scalar equation holds,

$$
 w_*=\operatorname{clip}_{[0,1]}
 \left(\frac{l/2+\beta t k+qD/r}{L}\right),
 \qquad t=\langle k w_*\rangle .
$$

Indeed, the gradient is zero in the interior and has nonpositive inner product with every allowed displacement at a clipping boundary. The negative quadratic remainder proves the claim for finite displacements. For any other preparation,

$$
 S(w)\le S(w_*)+(\mu+C_0)(W-W_*)+2q(E-E_*).
$$

Find such a profile at $S(w_*)=S_*$, with $E_*$ equal to the cap when $q>0$. For every $S(w)\ge S_*$ and allowed energy the inequality forces $W\ge W_*$. The profile itself attains equality. A local root finder can therefore identify a **global** optimum once these inequalities and equalities are checked. This argument gives a sufficient condition, with no assumption that certificates exist at all budgets.

## Numerical evaluation

With $q=0$, set $p=(l+2\beta t k)_+$, $\mu=\langle k p\rangle/(2t)$, and solve $S(p/(2\mu))=S_*$ in $.24<t<.29$. The result is $t=.26285020$, $\mu=.07638895>\beta\|k\|^2=.07004876$. To check the upper clip over the whole half-line put $U=\sum_n(n+2h)|b_n|/(n+h)$, with $n$ even. Then $|\operatorname{Re} I|\le U$, $|k|\le U/2$ by $\nu/(a^2+\nu^2)\le1/(2a)$ and $\nu r_j\ge1$. With $B>0$ these give $w_*\le.627$. We find $W_*=5.10536$. In particular $\Delta\le2$ implies $S\lesssim.97440$, short of the target even at unlimited energy.

For finite caps, solve the three equations for $t,\mu,q$ using a composite frequency grid and refine using adaptive quadrature on $[0,\infty)$. The table reports the resulting minimum and the strict-concavity check.

| Energy cap | Minimum $\Delta$ | $\mathcal C$ |
|---:|---:|---:|
| None | 4.19085 | .9170 |
| 10,000 | 4.27912 | .9166 |
| 5,000 | 6.90891 | .9112 |
| 1,000 | 22.26621 | .8280 |
| 500 | 30.73941 | .7521 |
| 200 | 42.86093 | .5838 |
| 100 | 54.13413 | .3283 |
| 80 | 59.63252 | .1522 |

The scripts check the signal both by the moment expansion and by integrating the original squared amplitudes. Values and dual multipliers are in [budget.csv](budget.csv). The inequality is analytic. The evaluations use floating-point quadrature with refinement and residual checks, without interval enclosures. Recomputing the example with the Radau background moved the minima by about 0.0000025 or less. The last digits describe the saved numerical inputs only.

The bound exposes a particular high-frequency cost. Without an energy cap the optimum drives $w$ to zero at large $\nu$ and shifts nearly every high-frequency momentum. For $q>0$, $D/r$ grows linearly in $\nu$ and the optimal $w$ tends to one. The high frequencies are then mostly left unshifted. A physical mechanism would still need to implement the required profile and supply the energy.
