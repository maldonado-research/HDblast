# When more pairs carry less energy

[Guide](README.md) · [Numerical evolution](grid.py) · [Integer certificate](grid_exact.py)

Two initially occupied donor modes can convert into daughter pairs and back. We compare the same smooth pulse with and without a second, reversible reaction between the daughters. **Scattering raises the final pair count in both examples. At duration 5 it lowers the energy carried by the daughters. At duration 15 the daughters gain energy even as the pulse extracts net work.** The table gives totals for two donors in model B.

| Duration | Scattering | Pairs | Redirected fermions | Remaining donor energy | Daughter energy | External work |
|---:|:---|---:|---:|---:|---:|---:|
| 5 | off | 1.545336 | 0 | 1.618430 | 5.736534 | +0.235725 |
| 5 | on | 1.548356 | 0.039547 | 1.601789 | 5.687246 | +0.169795 |
| 15 | off | 0.188874 | 0 | 6.446920 | 0.691089 | +0.018769 |
| 15 | on | 0.324042 | 0.029275 | 5.946388 | 1.087363 | −0.085488 |

At duration 15 scattering releases an additional 0.500532 of donor energy. The daughters retain 0.396274 while the net work supplied falls by 0.104258. At duration 5 the extra donor energy released is only 0.016641, less than the 0.065930 drop in work supplied. The difference accounts for the decrease in daughter energy. The redirected particles alone cannot account for all the changes because the reaction also modifies coherent returns to the donor sector.

These are selected examples in a **finite, one-dimensional, driven system**. The calculation includes the energies of both original and redirected daughters, including rest energy. It has no expansion, thermal bath, irreversible loss or work reservoir dynamics. Negative work is a mean over the final state. Individual outcomes need not have the same energy as the input. The calculation gives no temperature or evidence of a primordial plasma.

## Hamiltonian and open channels

Use the two copies and the filters of the [earlier scattering calculation](../HDBLAST_WINDOW_20261215/scattering.md) on the one-dimensional grid of side and volume 8. A label $j$ denotes $x=j/8$ and physical momentum $2\pi x$ in units $\hbar=c=1$. All momentum sums are exact, with no wraparound. The initial donors have labels $+3,-3$, one in each flavor. Other modes start empty. Write

$$
 P_R(x)=\min(1,\max(0,2-|x|/R)),\qquad n(x)=4(1-4|x|)_+ .
$$

The real cubic matrix element for $a_i(q)\leftrightarrow b_i(k)c_i(p)$ is
$\sqrt{P_{1/2}(q)b(k)c(p)/8}$ at $q=k+p$, here using $x$ as the momentum argument. Model B uses $b=n,c=P_{3/4}$. Model F swaps those two filters. The quartic element for $c_1(p)c_2(r)\leftrightarrow d_1(u)d_2(v)$ is

$$
 \frac{\sqrt{P_{3/4}(p)P_{3/4}(r)n(u)P_{7/4}(v)}}{8},
 \qquad p+r=u+v .
$$

The $b$ particles are bosons. Each flavor has one fermion, of type $a,c$ or $d$, and a boson exactly when the fermion is $c$ or $d$. The ordered basis puts the flavor 1 fermion first. All edges then have positive sign for the vertex $d_1^\dagger d_2^\dagger c_2 c_1$ and its adjoint. Both directions of both reactions are kept, including returns to initially empty momenta. In F the inverse quartic reaches $c$ states outside the support of its cubic filter.

All daughters have mass 1 with energy $E(x)=\sqrt{1+(2\pi x)^2}$. Set $E_* = 1+E(3/8)$ and $M_a=\sqrt{2E_*}=2.668190\ldots>2$. A donor at either initial momentum has energy exactly $E_*$. Splitting into a stationary daughter and one carrying all the momentum is on shell. The other two initial splits have energy mismatches $-0.425969\ldots$ and $+1.00884298\ldots$. Both signs are retained. The filters are prescribed interactions. Relativistic free energies alone do not establish a covariant theory.

## Work and measurements

Let $C,S$ denote the Hermitian cubic and quartic matrices and $H_0$ the free energy. With $s=t/T$, set
$$
 H=H_0+g(s)V,\qquad V=C+\lambda S,\qquad g(s)=\sin^2(\pi s)
$$
on $0\le s\le1$, switching both interactions off outside. Use $\lambda=0$ or $1$. At readout the pair count is $\langle N_b\rangle=\langle N_c+N_d\rangle$, and the redirected count is $\langle N_d\rangle$. Let $E_{\rm out}=E_b+E_c+E_d$ now denote summed free daughter energies. The work identity is

$$
 W=\int_0^1 g'(s)\langle V\rangle_s\,ds
   =E_a+E_{\rm out}-2E_* .
$$

The two terms in the integral are accumulated separately. For B with scattering at duration 15 they are $-0.069807$ and $-0.015681$. Even though the interactions vanish at both endpoints the driving can perform work. At duration 5 the F control changes the pair count from 1.545336 to 1.616641 and daughter energy from 5.736534 to 6.029082. The F control shows that the energy decrease at duration 5 depends on which states couple.

## Checks and duration dependence

Run the following from this directory.

~~~sh
python3 -I -B grid.py
python3 -I -B grid_exact.py --cross-check
~~~

The first command uses NumPy and SciPy. The second uses an independent integer calculation for B and compares to the first solver. Omitting the flag runs the certificate alone with the Python standard library.

The numerical solver enumerates the reachable states by following Hamiltonian edges, giving 331 states for B and 6,127 for F. DOP853 integrates the wave and work together. With relative tolerances $10^{-9}$ and $10^{-12}$, absolute tolerances one thousandth as large, the maximum observed change in reported outputs was about $10^{-8}$. At the tighter setting both the probability and work residuals were below $10^{-12}$. B endpoint comparisons with the independent calculation differed by less than $7\times10^{-12}$.

Two broader checks average the **results** over a uniform distribution of durations. For B on $[4.9,5.1]$, scattering changes the average count by $+0.002989$ and daughter energy by $-0.049402$. On $[14.5,15.5]$ the changes are $+0.131983$ and $+0.385171$. Mean work in the latter case goes from $+0.018341$ to $-0.085738$. Six- and twelve-node Gauss–Legendre averages agreed within $10^{-9}$ here. These averages and the F run are numerical checks only.

### Certified B intervals

The integer calculation below controls endpoint errors to $10^{-8}$ for each reported expectation before display rounding. The signs of the pair and daughter-energy changes in the table persist for **every** duration within $0.0001$ of each center. At duration 15 the two work signs persist throughout that neighborhood too.

For the duration bound, subtract the constant $2E_*$ and write $D=H_0-2E_*$. In normalized time the wave satisfies $i\psi'=T(D+gV)\psi$. Set $\phi=(D+gV)\psi$. Initially $\phi=0$ and
$$
 \phi'=-iT(D+gV)\phi+g' V\psi .
$$
Unitarity bounds $\|\phi(s)\|$ by $\|V\|\int_0^s |g'|$. Differentiating the wave equation in $T$ and applying the same argument gives
$$
 \|\partial_T\psi(1)\|\le\int_0^1\|\phi(s)\|ds
 \le \|V\|\int_0^1(1-s)|g'(s)|ds \le 5.
$$
The weighted integral is one by symmetry. Centering any diagonal observable at its midrange bounds the derivative of its expectation by five times its range. The ranges of count, daughter energy and work observable $D$ are at most $2,20,20$. Thus the count difference changes by at most $0.002$, the daughter energy difference by $0.020$, and either work by $0.010$ on the stated neighborhoods.

The same signs also hold for **uniform averages** of radius $h=1/200$ around each center. The bound $\|\partial_T\psi(s)\|\le5$ holds for every $s$, by truncating the integral of the nonnegative majorant at $s$. Differentiating the evolution again gives
$\|\partial_T^2\psi(1)\|\le2\cdot5\int_0^1(13+5g)\,ds=155$.
For a centered observable of spectral range $R$ the absolute second derivative of its expectation is at most $R(155+5^2)=180R$. The linear term integrates to zero, so averaging changes a single expectation by at most $30Rh^2$. For changes between two runs this costs at most $0.003$ in the count and $0.03$ in daughter energy. For each individual net work the allowance is $0.015$. The certified endpoint margins exceed these costs. This argument does not certify the much wider numerical averages above.

### How the integer check bounds the wave error

The certificate directly lists the zero-momentum states in B, including 15 with two donors, 90 with one pair, 199 with two original pairs and 27 with redirected fermions. It constructs forward edges and inserts their adjoints. It stores real and imaginary components in units $1/L$ with $L=2^{80}$.

1. **Coefficients.** Machin's identity and alternating arctangent sums enclose $\pi$. Integer square roots round each positive interaction edge down with error below $1/L$. At most 32 entries per row give matrix error at most $32/L$, and row sums verify $\|V\|<5$. The grid spacing $\pi/4$ is rounded down within $1/L$. Each daughter energy therefore has error at most $(1+|j|)/L$ by the unit Lipschitz bound and the square-root floor. In the donor energy, approximating $E_*$ adds at most $4/L$ since the derivative with respect to $E_*$ is at most one. The support has $|j|<28$. Even summing four particle energies and subtracting two initial donor energies gives error below $160/L$. Direct checks give $\|D\|<13$ and the observable ranges used above.
2. **Local expansion.** Use 128 steps, $s=(l+x)/128$ with $0\le x\le1$. For $\psi=\sum_j p_jx^j$, $g=\sum_j g_jx^j$, the recurrence is
$$
 p_{j+1}=\frac{-iT}{128(j+1)}
 \left(Dp_j+V\sum_{k=0}^j g_k p_{j-k}\right).
$$
   Keep degree 24. On the complex circle $|x|=8$, $|g|\le\cosh^2(8\pi/128)<1.1$. Along any radius the exact solution starting from a computed vector of norm at most two is bounded by $2\exp[8(15/128)(13+5\cdot1.1)]<2\cdot3^{18}$. Cauchy's estimate bounds the tail at 1 by $2\cdot3^{18}\,8^{-25}(8/7)$.
3. **Rounding.** The pulse coefficients follow from $(1-\cos(\alpha+\omega x))/2$, with reduced phase $\alpha\in[-\pi,\pi]$ and $\omega=2\pi/128$. The integer phase and frequency errors are at most $2/L$ each. Degree 48 at the rounded phase gives sine and cosine errors below $1/L$ before flooring. The derivative of $\omega^k/k!$ is bounded by one on $[0,1]$. Including the final floor gives error below $8/L$ per pulse coefficient. The absolute coefficient sums through degree 23 are below two for both the computed and exact series, using $1+(\exp(\omega)-1)/2$ for the latter.
4. **Accumulation.** The code checks all computed coefficient norms are at most 128. Each recurrence floors once per real coordinate, contributing at most $\sqrt{662}/L<26/L$. Let $R_j/L$ bound the largest coefficient error through order $j$ for the same step input. Starting at $R_0=0$, it suffices to take
$$
 R_{j+1}=\max\left(R_j,\ 26+\frac{15}{128}
 [160\cdot128+32\cdot2\cdot128+5\cdot24\cdot8\cdot128]
 +\frac{15(13+2\cdot5)}{128(j+1)}R_j\right).
$$
   The three bracketed terms bound errors from the diagonal, the interaction matrix and the pulse. Summing the 24 coefficient errors and the analytic tail bounds the local error. Exact propagation on each real step preserves distances, so adding all 128 local bounds gives global error $e<10^{-10}$. For each endpoint expectation the error is below $20(2e+e^2)+4\cdot160/L<10^{-8}$. This check uses the free-energy difference for work. The split into cubic and scattering integrals comes from the numerical solver.
