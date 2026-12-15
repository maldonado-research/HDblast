# At fixed density, which daughter species sets the first correction?

[Study guide](README.md) · [Finite-system verification](seriescheck.py) · [Cube calculation](density.py) · [Dilute comparison](slab.md)

With the number of incoming particles increasing with the box volume, the two effects of sharing can survive together. Bosons can stimulate another creation in the same state. Fermions can block it. The balance at early time is given by the difference of two sums of squares. In an example below, changing which daughter species occupies the narrower momentum region **reverses the sign** of the first correction, even though every isolated donor has the same conversion probability in the two models.

We take derivatives at zero time in a finite box and then take limits of the coefficients. We have no uniform remainder bound here. A positive correction at order four does not imply sustained growth, thermalization or cosmological heating.

## 1. Finite-system identity

Use a time-independent Hamiltonian with a finite set of momenta, one mode per species and momentum. Write
$$
 H=H_0+A+A^\dagger,\qquad
 A=\sum_{q,k}h_{qk}\, c_{q-k}^\dagger b_k^\dagger a_q .
$$
The donor $a$ and daughter $c$ are distinct fermion species and $b$ is bosonic. Momentum addition is ordinary, with no wraparound. Set absent matrix elements to zero. $H_0$ is the sum of free energies times occupations. Put $\Delta_{qk}=E_c(q-k)+E_b(k)-E_a(q)$. Initially the daughters are empty and each donor independently has diagonal Bernoulli occupation $f_q$. All results include inverse conversion. There are no independent daughter collisions. Total donor plus daughter fermion number is conserved and the boson count always equals the daughter fermion count. This bounds the accessible space even without imposing an extra boson cutoff.

Write $w_{qk}=|h_{qk}|^2$. Define the integrated strength of one donor and the initial weights reaching one mode of each daughter species by
$$
 \Gamma_q=\sum_k w_{qk},\qquad
 B_k=\sum_q f_q w_{qk},\qquad
 F_p=\sum_q f_q w_{q,q-p}.
$$
The common sum of $B_k$ and $F_p$ is $G=\sum_q f_q\Gamma_q$. The mean pair count $Y$ satisfies
$$
 \boxed{\displaystyle
 Y(t)=G t^2+\frac{t^4}{3}\left[
 \sum_k B_k^2-\sum_p F_p^2-\sum_q f_q\Gamma_q^2
 -\frac14\sum_{q,k}f_q w_{qk}\Delta_{qk}^2
 \right]+O(t^6).}
$$
Each of $B,F,\Gamma$ has units of angular frequency squared. For equal totals a more concentrated distribution has a larger sum of squares in the sense of majorization. The two sharing terms compete with the single-donor saturation term and the detuning term. Even if the boson term wins over the fermion term, the total correction may still be negative.

### Derivation

Fix an occupied set $D$ of donors. Subtract its initial free energy $E_D$, set $R=H_0-E_D$, and write $v=A|D\rangle$, $w=A^2|D\rangle$, $\gamma=\sum_{q\in D}\Gamma_q$. Reversing one conversion from $v$ must return to the original donor momentum. Thus $A^\dagger v=\gamma|D\rangle$. The one-pair part of the evolved state through cubic order is
$$
 -itv-\frac{t^2}{2}Rv+\frac{it^3}{6}(R^2v+\gamma v+A^\dagger w).
$$
The two-pair part starts at $-t^2 w/2$. Taking norm squares, with weight two for the latter, gives the fourth-order coefficient
$$
 -\|Rv\|^2/12-\gamma^2/3+\|w\|^2/6 .
$$
Here $\|Rv\|^2=\sum_{q\in D,k} w_{qk}\Delta_{qk}^2$. For two distinct donors $q,r$, the two time orders of emission add with the same sign because the fermion bilinears are even and use distinct fermions in every nonzero contribution. Distinct assignments of the outgoing momenta cannot interfere at this order. For a final pair of fermion labels $p,s$ and boson labels $k,l$, equality of the unordered donor sets $\{p+k,s+l\}=\{p+l,s+k\}$ requires $p=s$ or $k=l$. The former is blocked, the latter is the same assignment. Consequently
$$
 \|w\|^2=4\sum_{q<r\in D}\sum_{k,l} w_{qk}w_{rl}
 \big(1+\delta_{kl}-\delta_{q-k,r-l}\big),
$$
where the order on donors is arbitrary. The two deltas cannot both equal one for distinct donors. The constant cross terms cancel the off-diagonal part of $\gamma^2/3$. Averaging over inputs gives factors $f_q f_r$ for distinct donors. Adding the $q=r$ terms to both sharing sums changes nothing because $k\mapsto q-k$ is one-to-one at fixed $q$. This yields the boxed expression.

Odd powers vanish through order five even for complex $h$. A closed path through the diagonal count observable at this order has zero, two or four conversion steps plus diagonal real insertions. With four it either returns through the initial state or reaches two pairs. The same assignment argument forces conjugate couplings on the reverse path, so those products are real. The odd Taylor prefactors are imaginary and cancel in the expectation. This argument makes no assumption of evenness at all higher orders.

## 2. Taking the density limit

Let the box volume be $V$ and the momentum spacing $2\pi/V^{1/3}$ in three dimensions. For bounded, piecewise continuous kernels on fixed compact regions with regular boundaries take $h_{qk}=g(q,k)/\sqrt V$, $f_q=f(q)$ and continuous free dispersions there. Use ordinary grids approaching the regions. After writing each expression in terms of $g$, each normalized sum $\sum/V$ converges to an integral with measure $d^3p/(2\pi)^3$. In particular $\Gamma_q$, $B_k$ and $F_p$ have continuum counterparts obtained by integrating $|g|^2$ with their indicated weights. In $Y/V$ both sums of squares have a finite limit at order four. This follows directly by expanding the squares into compact multiple Riemann sums. The [three incoming donors](slab.md) were a different scaling.

### An example with two opposite answers

Choose a momentum cube of $m^3$ possible donors at common filling $f>0$. Each donor has $\ell^3$ channels with $w=1/\ell^3$, where $\ell\le m$. Set the time unit so $\Gamma_q=1$. Take constant single-particle energies satisfying $E_a=E_b+E_c$. This flat dispersion is a controlled comparison. It is not a relativistic mass shell.

In case B every donor emits into the **same boson cube** of side $\ell$ in grid points. The fermion momentum is fixed by subtraction. In case F every donor emits into the **same fermion cube**, with the boson momentum fixed by subtraction. There is no truncation of the other daughter's difference set. Switching cases interchanges the two square sums and leaves all isolated donors unchanged. At fixed widths in physical momentum space, $m$ and $\ell$ grow in proportion to $V^{1/3}$.

In case B, $\sum_k B_k^2/m^3=f^2(m/\ell)^3$. The one-dimensional overlap lengths of the two discrete intervals have a plateau of height $\ell$ and length $m-\ell+1$, and two ramps of heights $1,\ldots,\ell-1$. Their squared sum is $(m-\ell+1)\ell^2+2\sum_{j=1}^{\ell-1}j^2$. The three axes factor, so
$$
 D_{m,\ell}=\left(\frac m\ell\right)^3-
 \left(1-\frac{\ell}{3m}+\frac{1}{3m\ell}\right)^3,\qquad
 \frac{Y(t)}{fm^3}=t^2+\frac{\pm fD_{m,\ell}-1}{3}t^4+O_m(t^6).
$$
Use the plus sign for B and minus for F. At $\ell=m/2$, $D_{m,\ell}\to 8-(5/6)^3=1603/216$. Hence the limiting quartic coefficient in case B changes sign at $f=216/1603\simeq0.134747$. At $f=1/4$ the two cases give the following exact limits per initially occupied donor in expectation.

| Common cube | Coefficient of $t^2$ | Coefficient of $t^4$ |
|---|---:|---:|
| Boson | 1 | $739/2592\simeq+0.285108$ |
| Fermion | 1 | $-2467/2592\simeq-0.951775$ |

The threshold concerns the curvature correction in this chosen family. It is not a critical density for plasma formation. The case without sharing corrections would give $-1/3$ in these units.

## 3. A diagnostic for a rate approximation

For this resonant example, consider independent population equations whose time variable is $\tau=t^2$. For channel $q,k$ take flux
$$
 w_{qk}[n_a(q)(1+n_b(k))(1-n_c(q-k))-(1-n_a(q))n_b(k)n_c(q-k)].
$$
Subtract the flux from the donor and add it to each daughter per unit $\tau$. This choice deliberately reproduces the first nonzero term of the exact count. At zero the derivatives of the populations are $-f_q\Gamma_q,B_k,F_p$. Substitution gives $Y''(0)$ with respect to $\tau$ equal to $\sum B_k^2-\sum F_p^2-\sum f_q\Gamma_q^2$. Taylor expansion therefore predicts a factor $1/2$ where the exact unitary result has $1/3$. When nonzero it overstates the magnitude by **50%**. This is a test of this specific factorized short-time approximation. It says nothing by itself about Boltzmann evolution after coarse graining over long times.

[seriescheck.py](seriescheck.py) independently multiplies a many-body Hamiltonian on occupation states. [density.py](density.py) checks the full three-dimensional sums against the interval formula and verifies the rational limits. For related physical questions see [Kaiser, Malaney and Starkman](https://arxiv.org/abs/hep-ph/9302261) on stimulated boson emission in neutrino decays and [Hu and Rosenhaus](https://arxiv.org/abs/2503.09932) on density corrections in a different kinetic limit. Neither fixes the source or couplings used here.

## 4. A check on what the series leaves out

The finite test uses four possible donor momenta, four boson momenta and seven fermion momenta. It checks 16 pure occupation patterns and three mixtures for each of ten coupling and energy choices. The largest discrepancy through fourth order was below $6\times10^{-15}$ in the reference run. In the fully occupied, exactly resonant four-donor examples the unnormalized fourth coefficients are $8/3$ for a single common boson momentum and $-16/3$ for a single common fermion momentum.

The cancellation of phases through order five does not extend indefinitely. Use donor and boson momenta $-1,0,1$ in that order, occupied donors $0,1$, all resonant energies except for an extra unit of energy at fermion momentum zero, and
$$
 h=\begin{pmatrix}i&1&0\\1&0&1\\0&1&1\end{pmatrix}.
$$
The code checks derivatives through order seven by an integer recurrence in the unnormalized boson basis and by the usual normalized occupation basis. The derivatives at zero, starting at order zero, are $(0,0,8,0,-66,0,-142,-504)$. Thus the coefficient of $t^7$ is $-1/10$. Conjugating the couplings gives $+1/10$ with the same $w$ and the same free energies. A kinetic approximation based only on the individual squared couplings loses this distinction. This is a phase test of a finite Hamiltonian. It is not evidence for any particular microscopic source.
