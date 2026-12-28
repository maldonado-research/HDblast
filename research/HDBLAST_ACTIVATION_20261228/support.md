# Why linear response cannot predict the probability of an interruption

[Quadratic source derivation](theory.md) · [Exact support tests](support.py) · [Response data](moments.csv) · [Threshold calculation](fold.md)

The model's local minimum $X_{\min}$ has a smooth first variation at the calculated tangency even though the gap width does not. Evaluate the perturbation of $X$ at the unperturbed stationary time. The time shift drops out because $X_u=0$. Let $Q$ denote the resulting centered Hermitian quadratic output in the incoming vacuum. The formal linear approximation at grazing would assign the normalized squared amplitude $Y=1+X_{\min}$ the law of $1+Q$. The calculation below tests that interpretation.

## A necessary moment inequality

For $Y\ge0$ with positive mean $\mu$, standard deviation $s>0$ and skewness $\gamma$, Cauchy–Schwarz for $\sqrt{Y}$ and $Y^{3/2}$ gives $\mu\langle Y^3\rangle\ge\langle Y^2\rangle^2$. Expanding yields

$$
 \gamma\ge s/\mu-\mu/s .
$$

At the reference fold take $\mu=1$. The linear quadratic output gives $s=4.27885$ and $\gamma=-0.03084$. A nonnegative variable would need $\gamma\ge4.0451$. With those same centered moments the mean would have to be at least $s(\sqrt{\gamma^2+4}-\gamma)/2\simeq4.345$. These numbers diagnose a failure of the proposed law. They do not predict a corrected mean, a shift of the critical threshold or the opening probability. The linear scale $s/|X_r|\simeq0.02485$ exceeds the distance to either nearby matched threshold. Extrapolating the local Taylor formula over this range has no justification.

For $K$ independent identical species with fixed total weight, let $Y_K=1+K^{-1}\sum_i Q_i$. Its standard deviation and skewness are each divided by $\sqrt K$. A necessary condition becomes $K\ge s^2-s\gamma\simeq18.44$. Across the four computed derivative sets the right side ranges from 18.44 to 18.62. This is a test of a particular approximation, **not a lower bound on the number of physical fields**.

## Higher moments make the test stricter

Write $W=\sum_i Q_i$. If $Y_K\ge0$, then for every real polynomial $p$ of degree at most $d$,

$$
 \langle (K+W)p(W)^2\rangle\ge0 .
$$

The matrix $H_{ij}=K M_{i+j}+M_{i+j+1}$ for $0\le i,j\le d$, $M_j=\langle W^j\rangle$, must be positive semidefinite. The [integer calculation](support.py) reads the [decimal gradient table](derivatives.csv) as exact fractions. It clears denominators by a common positive scale $L$, applying the same test to $LW$ and $LK$. From the Riccati equation in [the derivation](theory.md), for one oscillator with $s_a=|A|^2$ the cumulants have $\kappa_1=0,\ \kappa_2=2s_a$ and for $m\ge1$,

$$
 \kappa_{m+2}=2B\kappa_{m+1}
 +2\sum_{j=1}^{m-1}{m\choose j}\kappa_{j+1}\kappa_{m-j+1}.
$$

Sum with multiplicities, multiply by $K$ and convert to moments by differentiating the exponential of the cumulant series. Fraction-free symmetric elimination checks the signs of the leading minors. No zero pivot occurs before a failing negative pivot in the tested range.

| Last moment used | 3 | 5 | 7 | 9 |
|---|---:|---:|---:|---:|
| First positive integer $K$ passing this matrix test | 19 | 56 | 101 | 151 |

Only the 320-cell, 512-level table enters the last three columns. The arithmetic is exact on the supplied decimal coefficients. The coefficients themselves are from numerical evolution. Passing a finite list of tests guarantees no physical completion.

## Why no finite average repairs the entire law

A stronger statement follows under the specified quadratic interpretation. For one real oscillator in level ten the fitted $B=g_N/100$ is negative and $A\ne0$ on every grid tested. In the even Fock basis the operator $q=A c^2+\bar A c^{\dagger 2}+B c^\dagger c$ connects each even state to the next with a nonzero coefficient. Recursing from the vacuum therefore gives $|2j\rangle=p_j(q)|0\rangle$ for a polynomial of degree $j$. The quadratic has a self-adjoint closure on this sector, for example by the analytic-vector estimate in [theory.md](theory.md).

If the vacuum spectral measure were supported above some finite lower bound $b$, then $\langle2j|q|2j\rangle\ge b$ for every $j$ by integration against $|p_j|^2$. Yet this expectation equals $2jB$, which tends to minus infinity. Thus the vacuum law of this one term is unbounded below. The other oscillator terms act on independent factors. Their sum has positive probability in some bounded interval. Convolution and any finite positive rescaling leave the full support unbounded below. The same is true after averaging any finite number of independent copies.

This proof concerns the signed linear response, whose extreme tails need not be accurate. It says nothing about the weight of those tails at large $K$. A large-$K$ expansion can still approximate central fluctuations, and the symmetrized two-point kernel alone does not force this particular higher-moment prescription. A physical history must respect positivity and evolve the nonlinear force and both gravitational constraints. Random incoming physical squeezes also change the initial budget. The [paired experiments](fold.md) keep that cost explicit.
