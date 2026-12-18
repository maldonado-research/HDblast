# A static spread in the common coupling

Preparation sensitivity · [Model](threshold.md) · [Replay](spread.py) · [Results](spread.csv)

The detuned donors have energies $d\pm h$ with $d=0.125$, $h=0.00125$. The pair lattice has $a=6J=0.48$. For each realization draw the common coupling parameter $q=g^2/a$ uniformly from $[d(1-r),d(1+r)]$ and hold it fixed in time. Uniformity refers to $q$. It induces a density proportional to $g$ for positive $g$. The measured probability sums over both donors.

At the central coupling $q=d$ the odd initial state retains probability 0.000136864 at late times. A relative half-width of just 0.01% raises its ensemble mean to 0.00753405. **Only 1.596% of those draws have a second bound state, yet that state accounts for 98.18% of the odd mean.** The narrow distribution barely crosses the threshold. Its mean is about 55 times the value at the center, so the central coupling is a poor estimate of the average.

| Relative half-width $r$ | Two bound levels | Odd initial state | Even initial state | Random phase |
|---:|---:|---:|---:|---:|
| 0, fixed center | 0% | 0.000136864 | 0.327902989 | 0.164019926 |
| 0.0001 | 1.595833% | 0.007534053 | 0.327903683 | 0.167718868 |
| 0.001 | 45.159583% | 0.231979349 | 0.327925490 | 0.279952419 |
| 0.01 | 49.515958% | 0.258294053 | 0.327922379 | 0.293108216 |

The last three columns give ensemble means of **infinite-time averages** in the infinite lattice. Two bound levels can produce persistent oscillations at fixed coupling. A finite observation window can give a very different probability. The distribution is a model choice, with no time-dependent noise or additional excitation.

## Counting the levels

Use the donor parity basis $(D_+,D_-)$, where $D_\pm=(D_1\pm D_2)/\sqrt2$. For a negative energy $-a x^2$ write $w(x)=W(-a x^2)$ with the transform defined in the model note. Set
$$
 e=d+a x^2,\qquad
 L_+=(2+x^2)w-1,\qquad L_-=1-x^2w .
$$
Eliminating the cubic field gives the inverse donor resolvent
$$
 F(x,q)=
 \begin{pmatrix}e-qL_+&h\\h&e-qL_-\end{pmatrix}.
$$
Each eigenvalue increases strictly with $x>0$ because differentiating the eliminated positive spectral integral with respect to the binding energy gives a positive contribution to the derivative of $F$. Put $b=2w(0)-1$. The edge determinant is $(d-bq)(d-q)-h^2$. Its first zero, near 0.06148028, lies below every tested interval. The deeper pole therefore exists for every draw. The second zero is
$$
 q_2=d+\Delta,\qquad
 \Delta=\frac{2h^2}{(b-1)d+\sqrt{(b-1)^2d^2+4b h^2}},
 \qquad q_2\simeq0.125012101041869.
$$
A second bound level exists only for $q>q_2$. At equality its donor direction has a nonzero even component, so the lattice norm diverges. There is no edge eigenstate. The upper-edge and interior exclusions of the model note hold over all three intervals. In particular $d-2a+bq+|h|<0$ even at the largest $q$.

The two-pole fraction is $\max(0,(rd-\Delta)/(2rd))$. Conditional on the Watson bounds in the model note, the replay checks the following brackets by rational signs of $\Delta[(b-1)d+b\Delta]-h^2$. That expression increases with both $b$ and positive $\Delta$.

| $r$ | Lower fraction | Upper fraction |
|---:|---:|---:|
| 0.0001 | 0.01595832523 | 0.01595832525 |
| 0.001 | 0.45159583252 | 0.45159583253 |
| 0.01 | 0.49515958325 | 0.49515958326 |

## Time and ensemble averages

For each pole $j$, take a real unit null vector $p_j$ of $F(x_j,q)$ in donor space. Its normalized full eigenvector has donor component $\sqrt{Z_j}p_j$. Normalizing the forced pair component, or differentiating the inverse resolvent with respect to binding energy, gives
$$
 M_j=p_j^T(\partial_x F)p_j
     =2a x_j-q\sum_{\sigma=\pm}p_{j,\sigma}^2 L'_\sigma(x_j),
 \qquad Z_j=\frac{2a x_j}{M_j}.
$$
The donor part of the propagator at late times is the sum of $Z_jp_jp_j^T\exp(i a x_j^2t)$ over all bound levels plus a decaying continuum term. The two distinct frequencies make all cross terms vanish under the time average. For an initial donor density matrix $\rho$ the result is
$$
 \overline S(q,\rho)=\sum_j Z_j^2 p_j^T\rho p_j,\qquad
 \mathcal S_r(\rho)=\frac{1}{2rd}
 \int_{d(1-r)}^{d(1+r)}\overline S(q,\rho)\,dq .
$$
One factor of $Z_j$ comes from the initial overlap and the other from measuring donors. The probabilities are bounded by one, so dominated convergence also permits ensemble averaging before taking the long-time average. For odd or even preparation use $p_{j,-}^2$ or $p_{j,+}^2$ respectively. A uniform phase in $(D_1+e^{i\phi}D_2)/\sqrt2$ gives $\rho=I/2$, the arithmetic mean of the two results.

In the CSV, columns ending in `deep` and `shallow` contain the contributions of the respective levels to the **full** ensemble average. The shallow term already includes the probability of drawing a coupling above threshold. Both columns use the same denominator $2rd$.

## Resolving the shallow level

The saved calculation integrates directly in $q$. The deep branch uses the full interval. For the shallow branch, write $q=q_2+10^{-9}(e^u-1)$ and integrate from $u=0$ to $\log(1+(rd-\Delta)/10^{-9})$, including the Jacobian. The scale in this change of variables is a numerical choice. It places nodes close to the onset where $Z$ starts at zero.

For each $q$ the code solves for the zeros of the two eigenvalues separately. It uses $t=q[(1+x^2)w-1]$, $s=\sqrt{t^2+h^2}$ and $m=d-q+x^2(a+qw)$. The eigenvalues are $m-t\mp s$. Computing $s-t=h^2/(s+t)$ avoids losing the small shift. The smaller donor-component probability is $h^2/[2s(s+t)]$, in the odd component on the deep branch and the even component on the shallow branch.

For this calculation the square-lattice angular formula of the model note gives, with $\xi=1+3x^2/2+\sin^2(k/2)$,
$$
 w=\frac{3}{\pi^2}\int_0^\pi\frac{\mathcal K(\xi^{-2})}{\xi}\,dk,
 \qquad
 w'=-\frac{9x}{\pi^2}\int_0^\pi\frac{\mathcal E(\xi^{-2})}{\xi^2-1}\,dk .
$$
Here $\mathcal K,\mathcal E$ are complete elliptic integrals with the parameter convention. The derivative follows from differentiating $\mathcal K(\xi^{-2})/\xi$. For $x>0$ the momentum panels start at $0,x,2x,4x,\ldots$ and end at $\pi$. At $x=0$ the value uses $k=\pi u^2$ and the right derivative is $-3\sqrt6/(2\pi)$.

### Independent integration in binding energy

A second calculation solves $\det F=0$ for $q$ at fixed $x$. The smaller coupling root follows the deep pole. Differentiating $p^TFp=0$ along a branch gives the exact Jacobian
$$
 \frac{dq}{dx}=\frac{M}{p_+^2 L_++p_-^2 L_-}.
$$
For the shallow branch use panels starting at zero and then at $x_*,2x_*,4x_*,\ldots$, with $x_*=M(0,q_2)/(2a)\simeq2.85\times10^{-5}$. Both methods check the integrated mass on each branch against one or the two-pole fraction.

The second calculation evaluates $w$ from the Laplace integral of $[e^{-t/3}I_0(t/3)]^3$ with weight $e^{-x^2t}$. To retain the derivative at the origin, subtract the first three large-$t$ terms expressed as
$$
 (3/(2\pi))^{3/2}(1+t)^{-3/2}
 \left[1+\frac{21}{8(1+t)}+\frac{897}{128(1+t)^2}\right].
$$
This leaves a remainder of order $t^{-9/2}$, integrated with $t=(u/(1-u))^2$. Add back the subtracted terms analytically. For $H_p=\int_0^\infty e^{-x^2 t}(1+t)^{-p}dt$, use $H_{3/2}=2-2\sqrt\pi x\,\operatorname{erfcx}(x)$ and $H_{p+1}=(1-x^2H_p)/p$, differentiating these expressions directly.

## Convergence and replay

Orders below count Gauss–Legendre nodes per panel. In the direct method the shallow coupling integral uses four times the listed outer order. The last column gives the maximum absolute change across numeric CSV entries against the saved direct calculation of orders 32 and 24.

| Method | Inner order | Outer order | Maximum change |
|---|---:|---:|---:|
| Angular, direct $q$ | 16 | 12 | $6.00\times10^{-15}$ |
| Angular, direct $q$ | 48 | 36 | $6.33\times10^{-15}$ |
| Bessel, inverse $x$ | 32 | 4 | $7.70\times10^{-10}$ |
| Bessel, inverse $x$ | 64 | 8 | $7.77\times10^{-13}$ |
| Bessel, inverse $x$ | 192 | 24 | $3.43\times10^{-13}$ |

The largest normalized branch mass error on the last inverse grid was $1.02\times10^{-12}$. The convergence comparisons are empirical. Only the fraction brackets above use rational sign checks. The calculation concerns indefinite retention in the specified one-excitation model. It does not determine any finite-time decay law.

With NumPy and SciPy installed, run `python3 -I -B spread.py` to recompute and validate the table. The optional `--write` flag regenerates the CSV.
