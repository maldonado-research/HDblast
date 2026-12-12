# Why the peak-energy crossing is unique

For the pulse and mass ratio in [the enclosure](enclosure.md), **exactly one** positive dimensionless duration $T$ gives outgoing particle energy density equal to the peak electric field energy density. It lies strictly between **18.970 and 18.974**. The enclosure puts the ratio $R$ below one up to the lower endpoint and above one from the upper endpoint on. Here we prove continuity for $T>0$ and strict increase for $T\ge18$. The argument concerns the externally imposed pulse.

## Freeze only the correction factor

Use $P=(w_++w_-)/2$, $z=(w_+-w_-)/(2T)$, $d=1-z^2$ and $y=T(P-T)$. After symmetry in $z$, the [spectrum](bound.md) gives
$$
R(T)=\frac{4q^2}{\pi^2}\int_0^1 dz\int_{y_0(T,z)}^\infty
A(T,y,z)e^{-2\pi y} C_T(y,z)\,dy,
$$
where
$$
\begin{aligned}
y_0&=T^2\left(\sqrt{1+\mu^2/(T^2d)}-1\right),\\
A&=T^2d+(3-z^2)y+3y^2/T^2+y^3/T^4,\\
C_T&=\prod_{\pm}
\frac{1-\exp[-2\pi T^2(1\pm z)]}{1-\exp[-2\pi(T^2(1\pm z)+y)]}.
\end{aligned}
$$
Work at $0\le z<1$. The endpoint $z=1$ has measure zero. On any compact duration interval inside $(0,\infty)$ the integrand extended by zero below $y_0$ is bounded by a fixed polynomial in $y$ times $e^{-2\pi y}$, since $0\le C_T\le1$. It is continuous in $T$ almost everywhere at each fixed duration. The only possible jump lies on the graph of $y_0$. Dominated convergence proves continuity of $R$.

For $x>0$ and $h\ge0$, the derivative of $(1-e^{-x})/(1-e^{-x-h})$ in $x$ is $e^{-x}(1-e^{-h})/(1-e^{-x-h})^2\ge0$. Hence $C_T$ is nondecreasing with duration at fixed $y,z$. Fix **any** $T_1\ge18$. Call the double integral without the prefactor $I(T)$ when $C_T$ is replaced by $C_{T_1}$, keeping $A$ and $y_0$ dependent on $T$. Then
$$
R(T_1)=\frac{4q^2}{\pi^2}I(T_1),\qquad
R(T)\ge\frac{4q^2}{\pi^2}I(T)\quad(T\ge T_1).
$$

## The moving lower edge cannot cancel the increase

For each $z<1$, Leibniz's rule gives the interior derivative and subtracts a boundary term. The needed derivatives follow from $2y_0+y_0^2/T^2=\mu^2/d$ and the formula for $A$,
$$
\partial_T y_0=\frac{y_0^2}{T^3(1+y_0/T^2)},\qquad
\partial_T A=2Td-6y^2/T^3-4y^3/T^5.
$$
On each compact $T$ interval with $T\ge18$, the absolute interior derivative has the same polynomial-times-exponential domination used for continuity. The boundary term is bounded uniformly in $z$ by the estimate below, even as $y_0$ tends to infinity. These bounds allow differentiation through the outer integral by dominated convergence.

**Positive interior term.** Keep only $0\le z\le0.5$ and $0.1\le y\le0.2$. Throughout this rectangle $d\ge0.75$ and $y_0\le\mu^2/(2d)<0.1$ for $\mu\le0.287$. Each denominator in $C_{T_1}$ is at most one, so $C_{T_1}\ge(1-e^{-\pi T_1^2})^2>0.99$. Also $e^{-2\pi y}>0.25$. The integral of the positive term is greater than
$$
2(18)(0.75)(0.5)(0.1)(0.25)(0.99)=0.334125 .
$$

**Negative interior terms.** Extend their absolute integrals to $y=0$, use $C_{T_1}\le1$ and replace the exponential by $e^{-6y}$. Their sum is at most
$$
\frac{6}{T^3}\frac{2!}{6^3}+\frac{4}{T^5}\frac{3!}{6^4}<0.00001 .
$$

**Boundary term.** The quantity subtracted at each $z$ is $A(T,y_0,z)e^{-2\pi y_0}C_{T_1}(y_0,z)\partial_T y_0$. Use $\partial_T y_0\le y_0^2/T^3$ and $y^j e^{-2\pi y}\le j!/6^j$, from the positive exponential series. A uniform bound on both the term and its integral over $0\le z<1$ is
$$
\frac{2!}{6^2T}+\frac{3(3!)}{6^3 T^3}
 +\frac{3(4!)}{6^4 T^5}+\frac{5!}{6^5 T^7}<0.0032 .
$$

Thus $I'(T)>0.33$ for $T\ge T_1$. In particular $R(T)>R(T_1)$ for every $T>T_1$. Since the starting duration $T_1$ was arbitrary, $R$ is strictly increasing on $[18,\infty)$. Together with the enclosed signs and continuity this proves existence and uniqueness. No monotonicity at shorter durations is needed.

Run `python -I -B unique.py` for the derivative inequalities and `python -I -B enclosure.py` for the signs. [The derivative checker](unique.py) uses exact fractions before converting report values to decimals. It bounds $e^{-x}$ above by $1/(1+x)$ and below by its fifth-order Taylor polynomial for $x\ge0$.
