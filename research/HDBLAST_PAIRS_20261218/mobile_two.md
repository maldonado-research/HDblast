# Two mobile pairs with real environmental sites

[Direct check](mobile_two.py)

This calculation tests the reflected and transmitted probability currents when each donor can convert into a pair with relative motion. A source arrives from the left with energy 5, both donors unconverted, both environments in their dressed ground states, and no incoming daughters. The slab length is 9.7, the conversion surplus is $1/8$ and the nearest-neighbor hopping is $J=0.08$. All channels in the free exterior with an excited environment are spatially evanescent. The numerical flux balance for a finite truncation **cannot** rule out escape to infinity in the internal coordinates. That question requires a separate spectral argument.

## Two finite matrices for each donor

On $s$ environment sites use unit bonds and diagonal $(1/8,65/8,\ldots,65/8,8)$. The last entry preserves the zero-energy vector $g_j\propto(-1/8)^j$ exactly. Write $h$ for this matrix and $R=2|0\rangle\langle0|-I$ for its endpoint reflection.

On $n$ relative sites use bonds $-J$ with diagonal $2J$ except for a final value $J(n-1)/n$. This puts a node at zero energy, with eigenvector $v_j\propto j+1$ for $j=0,\ldots,n-1$. The spectral weights for the pair at the endpoint (relative site one in the analytical convention) are the squared first components of the normalized eigenvectors. This is a Gauss–Radau rule for the relative spectral measure. Indeed, the length of a path starting and ending at site zero that samples the modified diagonal is at least $2n-1$. All moments through degree $2n-2$ agree with those of the semi-infinite chain. The pinned node's weight $6/[n(n+1)(2n+1)]$ goes to zero.

Adjoin an unconverted state and subtract $1/8$ from the relative energies in the pair sector. In the free spectral basis let $f$ be the vector of combined local energies including $h$. In the active slab diagonalize $\operatorname{diag}(f)+X\otimes R$, where $X$ couples the unconverted state with unit strength to the pair at the endpoint. Write $U$ for its real orthogonal eigenvector matrix and $g$ for the active eigenvalues.

## Direct matching of both directions

For a fixed spectator state of energy $f_j$ use diagonal exterior and interior wave numbers $K$ and $Q$ from $k_a^2=20(5-f_j-f_a)$ and $q_a^2=20(5-f_j-g_a)$. Choose positive real or positive imaginary roots. Let $P=\exp(iLQ)$. The two interior waves start at opposite faces with amplitudes $F$ and $B$ in the active eigenbasis. For unit columns incident from the left, continuity of the wave and derivative gives

$$
A F+C B=2K,\qquad C F+A B=0,\qquad
A=KU+UQ,\qquad C=(KU-UQ)P.
$$

Solve by eliminating $B$. The reflection and transmission blocks are $r=U(F+PB)-I$ and $t=U(PF+B)$. For each open spectator state the code checks the weighted flux identity on all propagating input columns. It keeps all reflected components for internal gap crossings. At the two outer boundaries only the propagating rows of $t$ enter the reported currents.

Keep donor B on rows and donor A on columns throughout. Denote the slab actions in that ordering by $r_A,r_B,t_A,t_B$. In particular, applying $r_B$ requires transposing before and after using the local blocks. Let $G$ multiply each component by the corresponding free propagation factor over the gap. The input $x$ returning to A and the input $y$ arriving at B obey

$$
x-G r_B y=0,\qquad y-G r_A x=G t_A e .
$$

The solver applies GMRES to the two directions together, with no parity reduction. The left exterior is $r_A e+t_A x$ and the right is $t_B y$, where $e$ denotes the incident column. Sum squared amplitudes with weights $k_{ab}/k_{00}$ over the corresponding propagating states to obtain each current.

## Reading the output

Use Python with NumPy and SciPy and run `python3 -I -B mobile_two.py`. The output order on each side is neither converted, A only, B only, both converted. For any sample with those four unnormalized currents $p_{00},p_A,p_B,p_{AB}$ the reported ratio is

$$
\frac{p_{AB}\sum_i p_i}{(p_A+p_{AB})(p_B+p_{AB})}.
$$

This is the joint conversion probability divided by the product of its own marginals. With reflection and transmission combined, the ratio exceeds one at all four tested gaps. Conditional on reflection it is below one and conditional on transmission it is above one. Selection by outgoing direction changes the population being examined. The change by itself says nothing about entanglement.

## Numerical checks

The default replay increases the number of environment sites and relative nodes together through $(8,6)$, $(12,10)$, $(16,14)$ and $(20,16)$. At incident energy 5, the last change in any of the 32 currents was at most $9.25\times10^{-11}$ in the reference calculation. The maximum absolute total flux defect on those grids was below $4\times10^{-15}$. A separate $(24,18)$ calculation changed the last-grid results by at most $1.37\times10^{-11}$. Comparing the $(20,16)$ check to the independent matching calculation with 20 environment continuum nodes plus a ground atom and 14 relative nodes gave a largest absolute difference of $6.04\times10^{-12}$. These are empirical comparisons, without certified approximation errors.

| Gap | Both donors converted, either direction | Joint over marginal product | Reflected ratio | Transmitted ratio |
|---:|---:|---:|---:|---:|
| 0 | 0.001255410 | 1.290 | 0.095 | 1.514 |
| 0.25 | 0.001362653 | 1.389 | 0.096 | 1.660 |
| 1 | 0.001280608 | 1.323 | 0.105 | 1.521 |
| 5 | 0.001377321 | 1.411 | 0.112 | 1.612 |

Two optional checks can be run from the same directory.

~~~sh
python3 -B -c "from mobile_two import run; run(24,18)"
python3 -B -c "from mobile_two import packet; packet()"
~~~

The first uses about 1.7 GiB of memory in the reference environment. The second uses the $(16,14)$ grid to average each current over a flat incident energy density on $[4.999,5.001]$. It uses five equally spaced energies and Boole weights $(7,32,12,32,7)/90$, with a three-point Simpson comparison on the same interval.

The largest absolute change from three to five energy samples was $6.04\times10^{-12}$. Comparing the five-point calculation on the smaller finite matrices with a seven-point Gauss calculation on the separate spectral grids gave maximum absolute differences of $9.86\times10^{-11}$ or less across the 32 averaged currents. The two methods model the same Hamiltonian, so agreement cannot establish that this Hamiltonian describes cosmological production.
