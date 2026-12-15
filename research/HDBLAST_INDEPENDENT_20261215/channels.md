# When does a sixth mode open?

[Overview](README.md) · [Onset energies](levels.csv) · [Numerical calculation](levels.py) · [Rational checks](checks.py)

**A small change in separation can close a channel.** At contact, each independent chain has five open modes below energy $4.99977857936$ in the narrow packet and six above the sixth onset. By gap $0.05$ only five remain open throughout the packet. The earlier [shared chain](../HDBLAST_SEPARATED_20261215/six.md) had six throughout, at every gap.

These are counts per escaping chain, with multiplicities. An open mode has a propagating wave available. Its transition probability depends on how the incident state couples to it. The bounds in this note apply to the counts and onset energies, without bounding the numerical errors of the transition probabilities.

## Counting the modes

Take the independent-chain model at full coupling, donor surplus $1/8$, mass 10, slab length $L=9.7$ and gap $d\ge0$. For escape down chain A, its endpoint projection vanishes along the outgoing tail. The remaining operator, including the B environment, is

$$
K_B=-\frac1{20}\partial_x^2-\frac18 N-\chi_A X_A+h_B+\chi_B X_B R_B,
\qquad R_B=2|0_B\rangle\langle0_B|-1 .
$$

The two bits record conversions, $N$ is their sum and $X_i$ flips bit $i$. The operator $h_B$ on sites $j=0,1,\ldots$ has unit bonds and diagonal $1/8,65/8,65/8,\ldots$. Reversing space and exchanging the letters gives the same levels for escape down B. The two channels have distinct final environments.

A level $\beta_j$ of $K_B$ opens at $e_j=49/8+\beta_j$ because the energy in chain A is $E-\beta_j$ and its band is $[49/8,81/8]$. We count strictly interior band energies. At the edge itself the outgoing group velocity vanishes. The upper edge cannot matter here, since $K_B\ge -5/4$. All levels used below are discrete. For example, the free ground channel starts at $-1/4$, and the finite comparison below gives a finite upper count for the whole subspace of interest.

Write $m(E,d)$ for the open count. At every nonnegative gap,

$$
m(4.999,d)=5,\qquad 5\le m(E,d)\le6\quad(4.999\le E\le5.001).
$$

The following bounds cover intervals of gaps, including both quoted endpoints.

| Incident energy | Six modes for all gaps from zero through | Five modes for all gaps starting at |
|---:|---:|---:|
| 5 | 0.0038694 | 0.0038696 |
| 5.001 | 0.0260224 | 0.0260226 |

The two intervening strips are unresolved by this check. No assumption of monotonicity or claim of a unique crossing is needed. In particular, for gaps at least 0.0260226 the whole narrow packet sees five modes per chain.

For selected gaps the sixth onset is

| Gap | $e_6$ rounded to 10 decimals |
|---:|---:|
| 0 | 4.9997785794 |
| 0.01 | 5.0003192808 |
| 0.02 | 5.0007674293 |
| 0.05 | 5.0017142041 |
| 1 | 5.0035402640 |

The rational calculation encloses all 72 entries $e_1,\ldots,e_6$ in [the table](levels.csv) within $8\times10^{-13}$ of the recorded decimals. This matters for quadrature. At the first three gaps the integration crosses an onset.

## Energy and localization

On either slab the local bit operator, including the conversion and $-N/8$, has minimum $-C$ with $C=(3+\sqrt{257})/16$. In B this follows by diagonalizing $R_B$ for this term alone. One need not commute it through $h_B$. Off both slabs the bit operator is bounded below by $-1/4$. With $T=-\partial_x^2/20$, a normalized mode at $\beta\le-1.124$ therefore satisfies

$$
\langle T\rangle+\langle h_B\rangle+
(C-1/4)\Pr(x\notin A\cup B)\le C+\beta < 0.065452.
$$

Less than 6.97% of its spatial probability is outside the two regions. Since the B chain has a gap of $49/8$, its probability outside its own ground state is less than 1.07%. This is a bound on the companion state conditional on the A exit, not a bound on the chance of taking that exit. The same inequalities hold for normalized superpositions in this low spectral subspace.

The energy of the escaping chain is at least $6.125$. Separating the system completely with the escaping chain still entirely excited would cost at least $6.125-0.25-5.001=0.874$ extra units in this window, absent another source. The $0.25$ allows both donors to have converted. A localized source retaining its attractive interaction is part of this energy balance.

## Five trial directions for every gap

Use the first three Dirichlet sines in A and first two in B, extended by zero. In each slab put the inactive bit in its converted state and $h_B$ in its ground state. Minimize the active bit energy in this trial space. The ground endpoint weight is $63/64$, so $\langle R_B\rangle=31/32$. The largest trial energy in each group is

$$
-\frac{3+\sqrt{1+256c^2}}{16}+\frac{(k\pi)^2}{20L^2},
\qquad (c,k)=(1,3)\text{ or }(31/32,2).
$$

Both are strictly below $-1.126$. The supports give a five-dimensional negative subspace even at contact. The remaining arguments bound how many more directions are possible.

## Comparing the infinite problem with rational forms

The calculation counts negative directions of $20(K_B-b)$, with $b=E-49/8<-1.10$. Each lower comparison bounds the number of **nonpositive** directions from above when the comparison has no null vector. Each upper comparison supplies strictly negative trial directions. The following details explain how [checks.py](checks.py) obtains the two comparisons.

**Companion chain.** Retain sites $0,\ldots,n-1$. For an upper form restrict all other components to zero. For a lower form split at the omitted bond, bounding its cross term from below by

$$
2\operatorname{Re}(\bar u v)\ge -|u|^2/5-5|v|^2 .
$$

Here $u$ is the last retained site and $v$ the first omitted site. Lower the retained terminal diagonal by $1/5$. After paying the other penalty the omitted block is still bounded below, in the scaled form, by $-\partial_x^2+20(49/8-5/4-b-5)>0$. This follows from the uniform tail diagonal, the two adjacent bonds and the unit bound on the interaction. The same argument covers values of the surplus between zero and $1/8$.

**Spatial exteriors.** Keep one extra length $L$ on each exterior. For the lower bound disconnect the remaining exterior, allowing arbitrary values at the cuts. Its form is positive even with the terminal correction. For the upper bound set the values at the cuts to zero and extend by zero. In the lower form the finite free matrix is positive since $h_B$ compressed to the retained sites is nonnegative before the $1/5$ penalty.

**A short constant interval.** Write $W$ for the scaled matrix potential after subtracting $b$, and $B_0$ for the largest absolute row sum. For the interval of length $s$ use the linear interpolant between endpoint values $u,v$. Its two diagonal blocks are $I/s+sW/3$ and its off-diagonal blocks $-I/s+sW/6$. The check subtracts or adds $B_0^2s^3 I$ at both endpoints.

To see the lower bound, subtract the interpolant $l$ from an arbitrary field, giving a zero-endpoint remainder $r$. Its kinetic cross term with $l$ vanishes. Since $B_0s^2<1$ and $\|r\|\le s\|r'\|/\pi$, its own form is strictly greater than $\|r'\|^2/2$ for nonzero $r$. The other cross term has magnitude at most

$$
\tfrac12\|r'\|^2 + 2B_0^2s^2\|l\|^2
\le \tfrac12\|r'\|^2 + B_0^2s^3(\|u\|^2+\|v\|^2).
$$

Thus discarding the remainder in the lower comparison leaves only positive omitted directions. For the upper comparison use the linear field itself.

**Joining intervals.** Each macroscopic constant segment starts with $s$ equal to its length divided by $2^{37}$. Join two equal intervals with diagonal endpoint blocks $x$ and cross blocks $y$. The midpoint has diagonal $2x$ and couples by $y$ to the sum of the outer endpoint values. Eliminate it by symmetric congruence, recording its negative directions and twice the previously counted interior directions. If $z$ is the resulting correction on the sum, the new diagonal is $x+z$ and cross block $z$. This works even for indefinite midpoint blocks by recording all pivot signs. Repeat 37 times. Exact invariant occupation sectors reduce the matrix sizes. Once the exteriors have been included, join the two remaining slab faces through the free gap, using one common trace at contact.

**Directed arithmetic.** Matrix entries are integers divided by $2^{146}$. At initialization and each scalar elimination, rounding alone changes each entry by at most one unit in this scale. The error norm is at most the matrix dimension in such units. Subtracting that much times the identity for lower forms, or adding it for upper forms, preserves the required ordering. A congruence exactly isolates each nonzero scalar pivot before rounding the remaining block. The signed perturbation therefore bounds the whole form in those coordinates. Substitution of traces, including the sum used in doubling, preserves the order. The check rejects a zero pivot. No floating-point inertia or bound on an eigensolver residual enters this comparison.

## A comparison for the whole half-line of gaps

We need more than isolated table entries to control all distances. Add a boundary term $-C_0$ at A's right face and $+C_0$ at the adjacent start of the gap. These terms cancel on equal traces. Allow the two traces to vary independently to obtain a lower comparison by enlarging the form domain. At contact the second trace is B's left face.

For B bit $j=0,1$, let $P_j$ project onto the following vector. Use the first five components of $((-1/8)^k)_{k\ge0}$ with zeros thereafter for the B chain, the A-bit vector $(1,1.06445)$ and the fixed B bit $j$. Normalize this tensor. Put

$$
C_0=4I+(c_0-4)P_0+(c_1-4)P_1 .
$$

The vectors approximate favorable interior states. The check only needs their exact rational projectors. In the gap the scaled free potential is at least $16I$. Replace it by $16I$ and minimize the gap form at fixed right trace, including the left penalty $+C_0$. On an eigenspace with initial penalty $c$ this leaves a right penalty

$$
c(d)=\frac{c+t}{1+ct/16},\qquad t=4\tanh(4d).
$$

Indeed the minimizer solves $y''=16y$ and $y'(0)=c y(0)$. For a fluctuation vanishing at the right end the cost excluding the left penalty is at least $4\coth(4d)|y(0)|^2$. Since $-4<c\le4$, the minimum exists and $c(d)$ increases or stays constant. At contact use $c(0)=c$. For $d\ge0.05$ a lower bound follows from $e^{2/5}>1+2/5+(2/5)^2/2$, giving $t\ge4(12/25)/(2+12/25)$.

Apply the lower comparison with five retained B sites to the two independent slab problems. The omitted tail on the A side now carries a negative trace term $-4I$. At both tested values of $b$ the scaled residual potential $20(49/8-5/4-b-5)$ exceeds 16. On a half-line this controls the trace strictly, by completing the square with the derivative. On the B side the omitted tail penalty is positive. Thus the eliminated tails contribute no nonpositive direction.

| $b$ | $(c_0,c_1)$ | A with $-C_0$ | B with contact penalty | B with lower penalty at 0.05 |
|---:|---:|---:|---:|---:|
| −1.126 | (1.10, −0.22) | 3 | 2 | 2 |
| −1.124 | (1.08, −0.45) | 3 | 3 | 2 |

The last three columns count negative directions of the rational lower forms, all nonsingular. Adding the A and B bounds gives the uniform counts stated above, in conjunction with the five trial directions.

## Resolving shorter gaps

For the two rows of the transition table evaluate the shifted form with six retained sites. At $0\le d\le0.002$ an upper form follows by using a constant field between equal faces and charging the gap potential for length 0.002. This gives six negative directions. For $0<l\le d\le u$ rescale the gap to the unit interval. Its kinetic term carries coefficient $1/d$ and its positive potential term coefficient $d$. A lower form uses coefficients $1/u,l$ respectively. An upper form uses $1/l,u$. These can be computed as a length $u$ segment with potential multiplied by $l/u$, or a length $l$ segment with potential multiplied by $u/l$.

The function `transition` covers the shorter gaps by adjacent intervals whose endpoints approach each transition from above or below. On the small-gap side the upper forms supply six negative directions. On the large-gap side the lower forms have five and no null direction. Combined with the uniform bounds this proves the two rows without extrapolating between samples.

## Obtaining and checking the onset table

The floating-point generator retains 10 B sites and checks again at 12. For a trial level $b$ diagonalize the local potential in each interval. For eigenvalue $a$, set $s=\sqrt{20(a-b)}$. On length $l$, the exact endpoint matrix in this mode has diagonal $s\coth(sl)$ and cross term $-s/\sinh(sl)$. Each exterior adds its positive decay constant at the adjacent face. To the number of negative directions of the assembled trace matrix add the number of negative zero-trace modes in the interiors, counted from the Dirichlet sines. This is the spatial quadratic form split into the solution with prescribed traces and the Dirichlet remainder. Bisection then estimates each onset, away from poles of the endpoint formula.

The independent check uses eight retained sites and the one-sided comparisons, with $b=e_j-49/8$ shifted by $-8\times10^{-13}$ for a lower form and $+8\times10^{-13}$ for an upper form. Their counts are $j-1$ and $j$ respectively. Thus each listed interval contains its specified infinite-system onset. The intervals in a row are disjoint. This bound covers the listed onset values even though the subsequent scattering calculation and mode functions remain numerical.

Run in this directory with the data in place.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -I -B levels.py
python3 -I -B checks.py
~~~

The first command checks the stored table if present or writes a new one if absent. The second requires only Python's standard library and the table.
