# Independent checks and related work

The main enclosure uses integer interval arithmetic. The three checks below use explicit solutions or independent quadrature. Their numerical evaluations are diagnostics. They do not certify the wave expansion for a time-dependent boundary.

## A smooth static shell

Take $a=4.6$, $M=9.44$, $H=0$ and zero power. Put $B=\sqrt{1+a^{-2}-M/a^4}$, $e=B-1$, $A=a(a^{-2}-2M/a^4)/B$, $p=A/(3a)-e$. These satisfy both [background equations](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md). This is a local static comparison using a prescribed effective stress, separate from the internal material model.

For the time-independent optical metric the conserved quantity $K=(h^2+G)/(2h)$ obeys $K^2=G(d)$ at turning depth $d$ and $b_e=1/K$. Solving the quadratic for the two legs and integrating gives
$$
 \Theta=2\int_0^d\frac{dy}{\sqrt{K^2-G(y)}},\qquad
 \ell=2K\int_0^d\frac{dy}{G(y)\sqrt{K^2-G(y)}} .
$$
The [code](replay.cjs) uses $y=d(1-u^2)$, polynomial divided differences at the turn, Simpson quadrature and bisection. At fixed elapsed conformal times $0.1/4.7$ and $0.5/4.7$, the angular gains over the shell are $2.14567\times10^{-10}$ and $2.67721\times10^{-8}$ radians. The ratio deficit is $0.7237674$ ppm. A centered difference in $\ell$ with step $10^{-4}$ gives $|b_e\,d\Theta/d\ell-1|<2\times10^{-11}$ at both times. This tests the direction formula independently of the window arithmetic.

## Exact time-domain check in a flat slab

In four spatial dimensions put reflecting planes at $y=0,d$. With Laplace frequency $p>0$ and three-dimensional tangential wave vector $\xi$, put $\kappa=\sqrt{p^2+|\xi|^2}$. Unit inward derivative drive with sign $-1$ at zero and zero derivative at $d$ give the opposite trace
$$
 \frac{1}{\kappa\sinh(\kappa d)}
 =4\sum_{k=0}^\infty \frac{e^{-(2k+1)\kappa d}}{2\kappa}.
$$
The first term is four times the free transform. This checks the normalization without geometric optics.

Drive a tangential point with $q_0(t/T)_+^2$ up to time $T$. Write $b$ for tangential distance, $r=\sqrt{d^2+b^2}$ and $x=t/r$. For $r<t<\min(r+T,\sqrt{9d^2+b^2})$, convolving the first image gives
$$
 \psi=\frac{q_0}{\pi^2 T^2}
 [x\sqrt{x^2-1}-\operatorname{acosh} x].
$$
The bracket vanishes at one and has derivative $2\sqrt{x^2-1}$. With $u=x-1$ its ratio to $(4\sqrt2/3)u^{3/2}$ lies between one and $1+3u/20$ by integrating $1\le\sqrt{1+v/2}\le 1+v/4$ with weight $\sqrt v$. Four test points compare the closed form with quadrature. This finite-time error bound belongs to the slab. [The tensor extension](finite.md) computes the drift of the polarization ratio before the next image.

## An independent spectral check with a curved boundary

On a flat spatial four-ball of radius $a$ use two boundary points at angular separation $\pi/2$, so $r=\sqrt2 a$. Let $x=pr$, $z=pa$. For degree $l$ and $n=l+1$ the regular interior radial solution is proportional to $I_n(pR)/R$. The Neumann-to-value multiplier at radius $a$ is
$$
 a I_n(z)/(zI'_n(z)-I_n(z)).
$$
Multiply by the addition kernel $n\sin(n\chi)/(2\pi^2 a^3\sin\chi)$ at $\chi=\pi/2$. Divide by the free Laplace kernel $pK_1(pr)/(4\pi^2 r)$. The resulting off-diagonal ratio is
$$
 \frac{4}{xK_1(x)}\sum_{k\ge0}^{\rm Abel}(-1)^k P_{2k+1},\quad
 P_n=\frac{n}{n-1+f_n},\qquad
 f_n=\frac{z^2}{2(n+1)+f_{n+1}}.
$$
The tail of the summand before its alternating sign tends to one. The Abel prescription matters. The code uses Euler weights $2^{-m}\sum_{j=k+1}^m {m\choose j}$ and sets $f_{4m+1}=0$ for backward recurrence. It uses extra decimal precision for cancellation, an asymptotic series through order 16 for $K_1$ and compares $m=2x+120$ with $3x+120$ to within $10^{-9}$.

| $x$ | 32 | 64 | 128 | 256 | 512 | 1024 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Trace / free | 5.81528 | 4.70933 | 4.28640 | 4.13287 | 4.06436 | 4.03170 |

The trend supports a factor of four at fixed angle. Even the last finite-frequency value differs appreciably from four. One cannot use these errors to calibrate the almost tangent rays on the moving shell.

## What existing work contributes

* [Caldwell and Langlois](https://arxiv.org/abs/gr-qc/0103070) already identified bulk gravitational shortcuts in five-dimensional brane cosmology. [Lin et al.](https://arxiv.org/abs/2312.17549) discuss gravitational and electromagnetic timing in higher-dimensional models. This note asks what an imposed tensor stress would transmit on one particular geometry. The existence of a shortcut is a known possibility.
* A [2026 preprint on interferometer forecasts](https://arxiv.org/abs/2611.31279) considers compact and warped models, including the suppression of several direct Kaluza–Klein signatures. Its detector projections do not carry over to the calibrated source used here.
* [Kodama, Ishibashi and Seto](https://arxiv.org/abs/hep-th/0004160) give the gauge-invariant brane perturbation framework. [Beig](https://arxiv.org/abs/gr-qc/9606055) explains the local linearized Cotton–York construction of TT tensors on conformally flat three-manifolds.
* [Visser](https://arxiv.org/abs/hep-th/9303020) relates the van Vleck determinant to geodesic focusing. [Gal'tsov and Khlopunov](https://arxiv.org/abs/2109.10586) discuss retarded potentials and tails in odd spacetime dimensions.
* [Stefanov and Yang](https://arxiv.org/abs/1607.08690) analyze how boundary wave data encode the null lens relation. [Hintz, Uhlmann and Zhai, §3](https://arxiv.org/abs/2005.10447) treat reflected Neumann waves. We use the transverse principal-symbol argument here, with the five-dimensional free kernel and the stated shell junction.
* [Ivanovici and Sanchez Sanz, 2026 preprint](https://arxiv.org/abs/2609.40114) study Neumann dispersion in strictly convex domains. The glancing regime is a specific reason to test the bandwidth dependence. Their setting supplies no numerical error bound for the present evolving shell.
* The [related reservoir study](https://doi.org/10.5281/zenodo.25165992) motivates testing spatial propagation separately from agreement in a homogeneous response. The [HRF causal tests](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal) motivate comparing two responses to one calibrated pulse. No parameter or observation from either project enters the intervals.

These references provide methods and comparisons. The source choice, timing relation, and numerical enclosures here are research calculations for this model. No priority claim or independent peer review is implied.
