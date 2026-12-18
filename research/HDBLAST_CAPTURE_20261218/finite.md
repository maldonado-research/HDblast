# Finite-volume check of the common cubic channel

Volume dependence · [Code](finite.py) · [Finite grids](finite.csv)

Two identical donors of energy $\delta=1/8$ couple to the same pair lattice at sites $0$ and $e_1$. There is one excitation in total. The free pair operator is $J(6I-A)$ with cubic adjacency $A$, $J=0.08$, $B=6J=0.48$ and $g^2=B\delta=0.06$. For the control, each donor has its own identical lattice.

The table estimates the persistent probability **in the two donors together** when the initial state is entirely in the indicated donor combination. The infinite-volume limit comes first. A finite lattice has recurrences.

| Initial donor state | Bound energy | Donor weight $Z$ | Persistent probability $Z^2$ |
|---|---:|---:|---:|
| Odd, common lattice | 0 exactly | 0.716901276 | 0.513947439 |
| Even, common lattice | −0.047228806 | 0.572628073 | 0.327902910 |
| Either parity, separate lattices | −0.027756777 | 0.600317193 | 0.360380732 |

The odd donor combination couples weakly to long wavelengths because the two conversion amplitudes cancel at zero momentum. At the chosen coupling this leaves a normalizable threshold state. The cancellation is absent on separate lattices.

## Reducing the finite Hamiltonian

The common-lattice Hamiltonian on $\mathbb C^2\oplus\ell^2(\mathbb Z^3)$ has coupling $g(|D_1\rangle\langle 0|+|D_2\rangle\langle e_1|)$ plus its adjoint. Reflection about the plane through the bond midpoint exchanges the donors. The normalized odd and even donors are $(D_1-D_2)/\sqrt2$ and $(D_1+D_2)/\sqrt2$. Their normalized lattice coupling vectors have Fourier intensities $w_-=1-\cos k_x$ and $w_+=1+\cos k_x$. For separate lattices either parity has $w=1$.

For each even $N$ we reverse the sign of the hopping across the wrap in **all three** directions of a cube of side $N$. The antiperiodic momenta are $k_i=(2m_i+1)\pi/N$ for $0\le m_i<N$, each triple of weight $1/N^3$. Define

$$
h=1-\tfrac13\sum_i\cos k_i,\qquad \epsilon=Bh,\qquad
I_p(E)=\left\langle\frac{w}{(\epsilon-E)^p}\right\rangle .
$$

Brackets denote this finite average or the normalized Brillouin-zone integral in the limit. Eliminating the pair gives the secular equation and donor weight

$$
F(E)=E-\delta+g^2 I_1(E)=0,\qquad
Z=\frac1{1+g^2 I_2(E)} .
$$

The second formula follows by normalizing the pair component $-g\widehat v/(\epsilon-E)$ for unit donor amplitude and $|\widehat v|^2=w$. Thus $Z$ is the squared overlap of the normalized bound state with the initial donor vector. Its contribution to the donor amplitude is $Z e^{-iEt}$.

For any function of $h$, symmetry under permutation of the axes lets us replace $w_-$ in the average by $h$ and $w_+$ by $2-h$. No sampled momentum has $h=0$. Consequently $I_{1,-}(0)=1/B$ **exactly** on each finite grid. With $W_N=\langle1/h\rangle$,

$$
E_-=0,\qquad Z_{-,N}=(1+\delta W_N/B)^{-1}.
$$

On a periodic grid the constant lattice mode instead has exactly zero odd coupling. Omitting that decoupled mode gives $I_{1,-}(0)=(1-N^{-3})/B$. Assigning it the value of the axis-averaged quotient at nonzero momenta would spuriously pin the donor pole. The antiperiodic grid avoids this ambiguity.

## Infinite-volume interpretation

In the infinite lattice $W=\langle1/h\rangle$ is finite since $h$ vanishes quadratically in three dimensions. The odd threshold vector is square integrable because $I_{2,-}(0)=W/B^2$. Strict convexity gives $W>1$. Therefore $F(0)$ equals $0$, $2\delta(W-1)$ and $\delta(W-1)$ in the odd, even and separate sectors, respectively. Below the band $F'=1+g^2I_2>0$ and $F$ tends to $-\infty$ as $E$ tends to $-\infty$. Each of the last two sectors has a unique negative root.

There is no additional upper pole. Shifting all three momenta by $\pi$ exchanges $w_-$ and $w_+$ and sends $h$ to $2-h$. Thus the smallest upper-edge value of $F(2B+)$ is $2B-2\delta W$. On $[-\pi,\pi]^3$ we have $h\ge2|k|^2/(3\pi^2)$. For the radially decreasing bound on $1/h$, replacing the cube by the equal-volume ball of radius $(6\pi^2)^{1/3}$ increases the integral. This gives $W\le3(6\pi^2)^{1/3}/4<2.924<B/\delta$. Hence $F$ is positive at the upper edge and increasing above it.

For every interior band energy there is a regular point $k=(q,q,q)$ with $0<q<\pi$ and positive $w$ in all sectors. A small patch gives a positive lower bound for the free weighted density on a neighborhood of that energy. Accordingly, for $z=x+i\eta$ near the energy from above, $\operatorname{Im}F(z)=\eta+g^2\langle w\eta/|\epsilon-z|^2\rangle$ is bounded below by a positive constant. The donor resolvent $1/F(z)$ stays bounded there. Stieltjes inversion implies that the donor measure is absolutely continuous inside the band. The only remaining possible band singularities are endpoint atoms, already checked above. The Fourier transform of the absolutely continuous part vanishes at long times by the Riemann–Lebesgue lemma. For a pure donor parity the donor subspace in that sector is one-dimensional, yielding the probability $Z^2$. Each individual donor has half that probability for either pure parity.

## Numerical checks

The code evaluates the Cartesian weights $1\pm\cos k_x$ directly. It sums the third finite direction algebraically. For $a=\cosh u>1$ the antiperiodic average of $1/(a-\cos k_z)$ is $\tanh(Nu/2)/\sinh u$, obtained from the logarithmic derivative of $T_N(a)+1$ with $T_N$ the Chebyshev polynomial. Differentiating in $a$ gives the higher inverse powers. Here $a=1+(1-\cos k_x)+(1-\cos k_y)-E/(2J)$ and $\epsilon-E=2J(a-\cos k_z)$. This reduces the work to order $N^2$ and uses blocks of 64 rows.

At $N=4,6,8$ a second calculation builds real-space matrices including the wrap bonds and diagonalizes their low levels. It checks the energies within $10^{-13}$ and squared donor projections within $10^{-12}$. At $N\le32$ explicit sums over all $N^3$ wave vectors check all three inverse moments. Beyond $N=64$ both negative levels and their weights agree to at least twelve decimal places. Convergence is slower at the threshold.

| $N$ | $W_N$ | Odd $Z_N^2$ | Odd $\partial Z_N/\partial\delta$ at fixed $g^2$ |
|---:|---:|---:|---:|
| 128 | 1.509866966 | 0.515200746 | −28.31 |
| 512 | 1.514756365 | 0.514260322 | −112.40 |
| 2048 | 1.515978637 | 0.514025633 | −448.77 |
| 4096 | 1.516182348 | 0.513986534 | −897.27 |
| 8192 | 1.516284204 | 0.513966986 | −1794.26 |

The leading corrections in the data are consistent with $N^{-1}$ and $N^{-3}$. The code forms $U_N=2W_N-W_{N/2}$ and $V_N=(8U_N-U_{N/2})/7$. The last two $V_N$ estimates are 1.516386059151977 and 1.516386059151978. The table at the top uses the extrapolation for the odd sector. The agreement is empirical and does not certify all displayed digits.

## Sensitivity to detuning

The CSV reports partial derivatives with $J$ fixed, varying one of $\delta$ and $g^2$ at a time. Implicit differentiation gives

$$
E_\delta=Z,\qquad E_{g^2}=-I_1 Z,\qquad
Z_\delta=-2g^2Z^3 I_3,\qquad Z_{g^2}=-Z^2I_2-I_1 Z_\delta .
$$

One-sided finite differences at $N\le16$ check all four derivatives. The odd energy derivatives approach $0.7169013$ and $-1.4935443$ on the bound side. At threshold $I_{3,-}(0)=\langle1/\epsilon^2\rangle/B$ grows in proportion to $N$ since its integrand behaves as $|k|^{-4}$ near zero. Thus the finite-volume residue slopes become unbounded. Along the tuned line $g^2=B\delta$ the derivative instead remains finite, $dZ_-/d\delta=-WZ_-^2/B$.

A small detuning to $g^2<B\delta$ makes $F_-(0)<0$ and removes the lower pole. The infinite-time odd donor probability then vanishes. For $g^2>B\delta$ a negative odd pole survives. Finite-grid slopes cannot be used to extrapolate a persistent probability across this transition.

## Reproduction

With NumPy and SciPy installed, run the following command. The 39 CSV rows contain finite values. Extrapolation results go to standard error.

~~~sh
python3 -I -B finite.py > replay.csv
~~~
