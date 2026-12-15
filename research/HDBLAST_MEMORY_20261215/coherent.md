# A shared quantum memory reverses the effect of scattering

[Study](README.md) · [Earlier resonant calculation](../HDBLAST_TRANSFER_20261215/resonant.md) · [Checks](coherent.py)

Two donors can decay in either order. Even a two-state memory can make the two orders interfere differently while every elementary transition has the same strength. In the example below, opening the same scattering channel **adds 5 percentage points** to the long mean fraction of initial donor energy retained by the daughters in one case and **subtracts about 9.78 points** in another. Neither case draws energy from the memory or net work from switching. A larger example also matches the entire interaction spectrum with scattering on and off.

## A closed model with two memory states

Use the five matched occupations $0,1,1',2,d$ of the [earlier model](../HDBLAST_TRANSFER_20261215/shell.md). The first two donors have distinct families and equal free energy $E$. The sites represent no conversion, a conversion in either family, both conversions, and both conversions followed by redirection of the two fermions into other species. In the selected momentum realization F the donors have momenta $\pm3/8$ in cycles per length. Each boson takes its donor's momentum. The fermions before and after redirection are at rest. With unit daughter masses and $E=1+\sqrt{1+4\pi^2(3/8)^2}$, donor mass $\sqrt{2E}$ makes every retained link conserve free energy and momentum.

Attach a common two-state reservoir with equal energies $R$ and equal momenta for both labels. Prepare it in $I/2$ and the system at $0$. The total free Hamiltonian in this subspace is $(2E+R)I$. Measure the daughter fraction of **initial donor energy** by
$O=\operatorname{diag}(0,1/2,1/2,1,1)\otimes I$.
With Pauli matrices $\sigma_i$ define

$$
U_1=\frac{\sigma_z+\sigma_x}{\sqrt2},\qquad
U_2=\frac{\sigma_z+\cos\phi\,\sigma_x+\sin\phi\,\sigma_y}{\sqrt2},\qquad
s=\frac{1+\cos\phi}{2}.
$$

In units with $\hbar=1$ take $H=H_0+g(t)V$, with a smooth nonnegative pulse vanishing at both ends. The interaction is

$$
\begin{aligned}
V={}&(|1\rangle\langle0|+|2\rangle\langle1'|)\otimes U_1\\
 &+(|1'\rangle\langle0|+|2\rangle\langle1|)\otimes U_2
   +\ell |d\rangle\langle2|\otimes I+\mathrm{h.c.}
\end{aligned}
$$

Each family acts on the same labels regardless of the other family's occupation. The separate emissions are even in fermion operators and use distinct species. The order dependence here comes from the shared memory. Both inverse processes are included. Up to a free phase the propagator is $e^{-ixV}$ with exposure $x=\int g(t)\,dt$. Since $\langle V\rangle$ is initially zero and conserved, mean switching power $\dot g\langle V\rangle$ vanishes throughout. Daughter energy remains fixed after switch-off. This is closed evolution under a prescribed control. No clock, decohering process or thermal equilibration is assumed.

**What agrees.** For any $\phi$, both $U_i$ are Hermitian unitaries with eigenvalues $+1,-1$, rank two, both singular values one and every entry of modulus $1/\sqrt2$. An isolated conversion gives probability $\sin^2x$ and the same individual label transition probabilities. The scattering link is unchanged when varying $\phi$ at fixed $\ell$. In the full graph, all microscopic probabilities from basis states agree through order $x^2$ since they depend only on the squared moduli at that order. These are short-time unitary probabilities. A continuous-time Markov rate would require an additional limit or rule.

**What differs.** The two paths from $0$ to $2$ add as $U_2 U_1+U_1 U_2=2sI$. Their relative unitary has half-trace $2s^2-1$, invariant under independent changes of label basis at each site. Thus tracing over the final labels need not remove the interference. At $s=0$ the second pair is exactly inaccessible from the input for all $\ell$, since $V^2$ acts as $2I$ there. The retained fraction is $\sin^2(\sqrt2 x)/2$. The sign reversal below uses strictly positive $s$ away from this special case.

## Solving for the retained energy

Write $L=\ell^2$, $t=4s^2$. The parameter $t$ here denotes a squared path amplitude. The graph is bipartite with even sites $0,2$ and odd sites $1,1',d$. On the even sites,

$$
V^2=M\otimes I,\qquad M=\begin{pmatrix}2&\sqrt t\\\sqrt t&2+L\end{pmatrix}.
$$

For any initial label vector the even amplitudes are $z(x)=\cos(x\sqrt M)e_0$ times that vector. The amplitude on $d$ is $-i\ell\int_0^x z_2(y)\,dy$ times the same vector. Hence, by normalization,

$$
F(x)=\langle O\rangle=\tfrac12\left[1-z_0^2+z_2^2+L\left(\int_0^x z_2(y)\,dy\right)^2\right].
$$

With $\Delta F=F_{\ell}-F_0$, Taylor expansion gives
$F_\ell=x^2+(t-8)x^4/12+O(x^6)$ and $\Delta F=-tLx^6/180+O(x^8)$.
Both comparisons therefore begin with a decrease for positive $s,\ell$.

Average over **finished** experiments of uniform exposure $0\le x\le X$. Use a bar for the limit $X\to\infty$ of that average. For $0<s<1$ the two distinct positive eigenvalues of $M$ are
$\lambda_\pm=2+(L\pm D)/2$, $D=\sqrt{L^2+4t}$. With $\omega_\pm=\sqrt{\lambda_\pm}$ and $p_\pm=(1\mp L/D)/2$,

$$
z_0=p_+\cos(\omega_+x)+p_-\cos(\omega_-x),\qquad
z_2=\frac{\sqrt t}{D}[\cos(\omega_+x)-\cos(\omega_-x)] .
$$

The two squared trigonometric terms average to $1/2$ individually and cross terms vanish. Writing $A=t/D^2$ yields
$\overline P_0=1/2-A$, $\overline P_2=A$ and
$\overline P_d=LA(4+L)/[2(4+2L-t)]$.
In particular $\overline F_0=1/2$ and

$$
\boxed{\displaystyle
\overline{\Delta F}=\frac{L(2+L)(t-L)}
 {2(L^2+4t)(4+2L-t)} .}
$$

The sign changes at $\ell=2s$ for $\ell>0$. This calculation reduces to the even-block algebra of the [unequal-donor example](../HDBLAST_TRANSFER_20261215/resonant.md#4-unequal-donors-and-a-test-of-robustness). Here the isolated conversion strengths stay equal. The elementary links agree in both rows. The spectra of the **assembled** interactions in these two rows differ.

| Two labels, $\ell=1$ versus $0$ | $s$ | Long mean gain | Gain at $X=1000$ |
|---|---:|---:|---:|
| A | $3/4$ | $1/20$ | $+0.05029947$ |
| B | $1/4$ | $-9/92$ | $-0.09846580$ |

## Matching the full spectra as well

Take eight conserved sectors of two labels each, all at the same free energy, initially $I_{16}/16$. This is a direct sum of closed experiments. There is no refreshing or switching of labels between sectors. In each column below use the indicated ordered pair $(a,b)$ to set $t=ab/64$ and $L=(a-b)/8$. Turn scattering off by replacing all $L$ by zero with the same $s=\sqrt t/2$.

| Choice | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| A | (10,9) | (15,12) | (18,14) | (14,5) | (21,10) | (20,7) | (19,2) | (31,2) |
| B | (15,14) | (10,7) | (14,10) | (21,12) | (20,9) | (18,5) | (19,2) | (31,2) |

The differences $a-b$ match column by column. Thus every elementary scattering coupling is fixed between A and B. The only change is in the phases of $U_2$. The multisets of $a$, of $b$, and of $ab$ each agree. With scattering, $\lambda_\pm$ are $2+a/8$ and $2-b/8$. Without it they are $2\pm\sqrt{ab}/8$. For each sector, the nonzero eigenvalues of $V$ are $\pm\sqrt{\lambda_+},\pm\sqrt{\lambda_-}$ each twice, plus two zero modes by bipartiteness and full even-block rank. Thus **the entire interaction spectra agree separately with scattering on and off**, including multiplicities. The eigenvectors need not have the same overlap with the preparation and observable.

Even all single-time site probabilities agree through $x^8$ for any starting site with uniform labels. Expand a site probability as an amplitude times its conjugate and trace over the labels. Each term of order $2n$ follows a closed walk of length $2n$ around the graph. A walk using the $d$ link $2r$ times contributes $L^r$. After canceling immediate reversals, the remaining label rotations trace a square loop $k$ times with $4|k|\le 2n-2r$. The normalized label trace is $\cos(2k\arccos s)$, a polynomial of degree $|k|$ in $t$. Indeed $U_1U_2$ has determinant one and trace $2s$, and one loop gives its square or inverse up to conjugation. The two rows have equal sums of every $L^r t^j$ for $r+2j\le4$, checked directly with integers or fractions. Odd lengths are impossible. Without scattering all orders agree by the equal multiset of $t$ and the finite-matrix series converges for every $x$.

For input $0$ with scattering, the energy difference $F_A-F_B$ starts at
$-113 x^{10}/99090432+O(x^{12})$ by the even-block series. Its long mean is positive. For each row the mean gain is the arithmetic mean of the eight rational expressions above.

| Sixteen labels | Long mean gain, rational bounds | Gain at $X=10^5$ |
|---|---:|---:|
| A | $(0.00198,0.00200)$ | $+0.00199089$ |
| B | $(-0.00141,-0.00140)$ | $-0.00140851$ |

These parameters were selected to exhibit opposite signs. The small gains here show logical nonuniqueness. They give no estimate of the typical effect in a large reservoir.

## Finite-exposure guarantees

The finite columns are numerical checks. The signs also follow from bounds. Across both tables and both scattering settings, $1/4\le t\le252/64$ and $0\le L\le29/8$. Thus $\lambda_-\ge 2-\sqrt t>0.01$ and $\omega_++\omega_-<4$ by Cauchy–Schwarz. Since $D\ge1$, the separation of distinct occupied frequencies among $\pm\omega_\pm$ exceeds $1/5$. The zero modes have no projection on the even input.

For a pure input decompose it into at most four frequency components of norms $r_i$. The expectation of $O-I/2$ is even in $x$ by bipartiteness. Its uniform average therefore equals its average on $[-X,X]$, so each off-diagonal term picks up a sinc of magnitude below $5/X$. Since $\|O-I/2\|=1/2$ and $\sum_{i\ne j}r_i r_j\le3$, the error from the long mean is below $7.5/X$ per setting. Convex averaging preserves this estimate within and across sectors. The gain error is below $15/X$. In particular the first table's gains exceed $0.035$ and fall below $-0.082$ respectively for all $X\ge1000$. The second table's signs hold for every $X\ge10^5$.

### Restoring the other momenta in a finite box

One can also keep all the momenta of [model F](../HDBLAST_TRANSFER_20261215/shell.md) with $m=8$. In each sector tensor each family's forward cubic map with its $U_i$ and the reverse with its adjoint. Tensor the scattering with the identity, using $\kappa=\sqrt{8L}$. The matched projector and the one-edge free energy differences are unchanged on appending the degenerate labels. The operator norm of each family's forward map is unchanged by tensoring with a unitary. Thus the same triangle bound $B=2+3\kappa/2<11$ and the same integration-by-parts estimate apply, including to label superpositions.

For the earlier sine-squared pulse, $0<\gamma\le10^{-14}$ and $X=10^5$, the projected-state comparison error is at most
$\eta=\gamma\,8^2 B[2+3XB/(2a_m)]/6<2.77\times10^{-6}$, where $a_m=2/\sqrt8$.
The absolute mean work per run as a fraction of the initial donor energy is at most $2\gamma B/(2E)<3.2\times10^{-14}$. The daughter fraction has norm at most one within the matched subspace, less than 14 outside, and no cross terms. The gain differs from the matched long mean by at most $15/X+2\eta+14\eta^2$. The sixteen-label A and B gains therefore remain above $0.0018$ and below $-0.00124$ respectively. This extension requires very weak, long pulses. Exact equality of assembled spectra and exact zero work were proved only in the matched subspace.

Run **python3 -I -B coherent.py** with NumPy. Fraction arithmetic checks the mixed moments, Taylor coefficients, gains and margins. A separate diagonalization of the full 10- and 80-dimensional matched matrices keeps coherences within degenerate eigenspaces and integrates each frequency difference directly.

The result limits what one can infer from isolated transition data alone. A population model assigning rates from elementary squared matrix elements would give identical predictions within each comparison. A reservoir that loses the ordering information, or a model with additional variables and memory, can behave differently. No derivation of these shared-label couplings from a microscopic plasma or higher-dimensional source is assumed.
