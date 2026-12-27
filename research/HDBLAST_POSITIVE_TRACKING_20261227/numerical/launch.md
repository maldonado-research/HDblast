# Does smoothing move the limiting event?

[Study](../README.md) · [Exact launch bounds](../pressure/pressure.md) · [Causal smoothing](../smooth/smooth.md) · [Numerical test](launch.py)

For the corrected angular input, a short causal delay distribution moves the estimated local minimum in the allowable lifetime from just before full power to just after the original source reaches full power. The change in lifetime is about **+1.995 parts per million**. These numbers refer to emitter proper time in units of the anti-de Sitter radius with light speed one.

| Input | Age of local minimum | Allowable shorter lifetime there |
|---|---:|---:|
| Corrected | 0.0999983730 | 0.0001623139900 |
| Corrected and smoothed | 0.1000036082 | 0.0001623143138 |

The lifetime increases by about $3.238\times10^{-10}$. The minimum arrives $5.235\times10^{-6}$ later, slightly more than the mean delay $5\times10^{-6}$. These are numerical estimates near launch. Only the unsmoothed estimate is compared here with a rigorous enclosure. The shift does not establish that all other constraints remain satisfied at the larger lifetime.

## Average the currents before imposing pressure

Use the source variables of the [pressure calculation](../pressure/pressure.md). Angular inversion is exact through this interval. With width $\Delta=10^{-5}$ define the causal average
$$
 \langle X\rangle(s)=\int_0^\Delta X(s-u)\frac{2}{\Delta}\sin^2(\pi u/\Delta)\,du .
$$
For the unsmoothed case use the identity. The emitter density and emitted power are $S=\langle\Sigma\rangle$ and $P=\langle J\rangle$ in this section. Their balance is $S'=-P$. The deficit current is $\langle Jd\rangle$. The lifetime allowed by pressure at each age is
$$
 \tau_{\rm lim}=\frac{2}{P}\left[\frac{e}{6(A-2eS)}Q-R\right],
 \qquad Q=S(g-8S)-P+\langle Jd\rangle .
$$
The stored density remains $3\tau P/2$ because the two branch powers and their matched inputs are both averaged. The nonlinear term in $Q$ depends on the averaged density. Equivalently,
$$
 Q=\langle(1-w)J_0+Jd\rangle+8\operatorname{Var}(\Sigma).
$$
The variance contribution to $\tau_{\rm lim}$ at the smoothed minimum is about $2.249\times10^{-12}$. Its derivative enters via $(8\operatorname{Var}(\Sigma))'=-16\operatorname{Cov}(\Sigma,J)$. The script evaluates both formulas for $Q$ and differentiates the second to locate the minimum.

## Independent computation

Run **python3 -IB launch.py** with NumPy and SciPy. The calculation integrates $\Sigma'=-w\Sigma(g-8\Sigma)$ using DOP853, splitting at age 0.10. This avoids using the closed-form density and the angular bounds of the enclosure. For the angle integral use Gauss–Legendre nodes on $t\in[0,1]$ with $u=t^9/2$ and its reflection. Integrate over delays with a second Gauss–Legendre rule split wherever the earlier age crosses 0.10.

The script samples the derivative on offsets from $-10^{-5}$ to $2\times10^{-5}$ around age 0.10, brackets a sign change and finds a stationary point with Brent's method. Neighboring values at offsets of $\pm10^{-6}$ from that point are higher. Doubling both quadrature orders from 48 to 96 and halving the maximum integration step from $0.1/24$ to $0.1/48$ changed both lifetimes by less than $10^{-14}$ and both ages by less than $10^{-11}$ in the reference run. These comparisons cannot exclude missed extrema or shared numerical errors.
