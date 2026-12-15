# Independent evolution in proper time

[Study guide](README.md) · [Python solver](independent.py) · [Repeated passages](cycles.csv)

We replay the two histories with the lowest and highest incoming field speeds at prior drag 0.30. For each we follow 64 bursts at rest width ratios 0, 0.0001 and 0.01. All six histories use the same [first-zero data](../HDBLAST_CROSSING_20261215/crossings.csv) and the same physical assumptions as the [main solver](cycles.cpp), including the diagonal occupation update. This test checks numerical implementation. It cannot assess whether the phase information discarded at each crossing matters physically.

## A different set of equations

Use [kinetic units](../HDBLAST_CROSSING_20261215/kinetic.md) with $a=1$ at the first zero. Here $x=k_{\rm com}/m_\phi$ and $\Omega=\sqrt{x^2+a^2\mu^2 S^2}$ is the dimensionless comoving particle energy. Let $C=2N(m_\phi/M)^2/(3\pi^2)$ and $I[b]=\int_0^\infty x^2 f(x)b(x)\,dx$. This gives $a^4\rho_\psi=C I[\Omega]$ and $3a^4p_\psi=C I[x^2/\Omega]$. We keep both $S$ and $U$ signed and locate the next zero by a directional event. Integrate $y=H/m_\phi$ as an independent variable in mass-scaled proper time using

$$
 y'=-3U^2-\frac32(\rho_\psi+p_\psi)-2(w+V)/a^4 .
$$

At the $j$th zero, $P=\exp[-\pi x^2/(a^2\mu |U|)]$ uses the incoming speed. Replace $f$ by $P(1-f)+(1-P)f$ and debit the change in $C I[x]$ from $a^4 U^2$. Between zeros we also integrate the work on gas and radiation together. Since decays cancel in the sum, differentiating $\Omega$ gives

$$
 (a^4\rho_\psi+V)'=C(a\mu)^2 S(U+yS) I[1/\Omega].
$$

At each subsequent zero we check this accumulated energy against $C I[x]+V$ and check the Friedmann equation against $y^2$. The work equation helps the adaptive solver resolve brief changes in particle energy, even for a stable gas with constant occupations between bursts.

## Numerical checks

Run `python3 -I -B independent.py` here with NumPy and SciPy. DOP853 uses relative tolerance $5\times10^{-13}$ and absolute tolerance $2\times10^{-16}$. Composite Simpson integration in $\sqrt{x}$ uses 160 panels up to $x=170$ and 320 up to $x=200$. The origin has zero weight. Each burst also checks the empty-state energy integral against $16g/\pi^3$ times the incoming kinetic energy.

The two grids differed by less than $1.9\times10^{-10}$ across the ten outputs at 42 saved checkpoints. The largest relative residuals at the zeros were below $1.2\times10^{-10}$ for the Friedmann constraint and $5\times10^{-9}$ for the combined work. Against [cycles.csv](cycles.csv) the fine-grid values differed by less than $1.3\times10^{-7}$ relatively, with absolute differences used at zero. Output cycle $j$ gives the debit at zero $j$ and the subsequent state just before zero $j+1$. These comparisons are numerical observations, without rigorous error certification.
