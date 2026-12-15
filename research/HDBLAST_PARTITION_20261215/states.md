# Bound states by matching at the slab faces

[Program and arithmetic checks](states.py)

Take $M=4K=20$, $a=L/2=4.85$, $t=x-a$ and $\chi=\mathbf1_{|t|\le a}$.
Write $W=-C+\ell S$, $N=\operatorname{diag}(0,2,1,1,2)$ and $D_x=-\partial_t^2/M-N/8+\chi W$.
Reflection about $t=0$ gives the even and odd subspaces.
The table counts states from $-5.15$ up to each upper limit. At $E=5$ the first pair of counts gives the open internal channels.

| $s$ | $\ell$ | Even to $-1.125$ | Odd to $-1.125$ | Even to $-1.100$ | Odd to $-1.100$ |
|---:|---:|---:|---:|---:|---:|
| 0.75 | 0 | 7 | 6 | 7 | 6 |
| 0.75 | 1 | 7 | 7 | 7 | 7 |
| 0.25 | 0 | 9 | 8 | 10 | 8 |
| 0.25 | 1 | 11 | 9 | 11 | 10 |

For each row, all these eigenvalues are simple. Gaps within the row exceed $0.0015$ and gaps within one parity exceed $0.010$. The first and third eigenvalues in increasing order are even, with $\beta_3-\beta_1<0.0396$ and $\beta_3<-1.2$. There is no eigenvalue within $0.003$ of either upper limit. The lower limits $-5.15$ and $-5.125$ are below the spectrum by $\|W\|\le3$. The program verifies the counts, simplicity and stated margins with rational arithmetic. It computes the individual energies and expectations in floating point.

## Counting on the full line

Keep the interior matrix $B=W-N/8$ and replace the exterior matrix $-N/8$ by the two scalar extremes $vI$, $v=-1/4,0$. The resulting operators bound $D_x$ in quadratic form order, also on each parity subspace. All trial energies here are below $-1/4$. If the two comparison problems give the same count below a trial energy and neither has a level there, the min-max principle fixes the count for $D_x$ and rules out equality at that energy.

In a basis diagonalizing $B$, each comparison problem is a direct sum of scalar square wells. For an interior eigenvalue $d$ and a trial energy $b>d$ put
$$
q=\sqrt{M(b-d)},\qquad
F_v(b,d)=\frac{Lq+2\arctan\sqrt{(b-d)/(v-b)}}{\pi}.
$$
Matching a cosine or sine to the decaying exponential gives $F_v=j$ with positive odd $j$ for even states and positive even $j$ for odd states. This phase increases strictly from zero. The count for $b\le d$ is zero. For $b>d$ away from equality the count is $\lfloor F_v\rfloor$ with parities as above.

The function `certify` checks trial endpoints proposed by scalar root searches. Its first step encloses the five values of $d$ by opposite signs at the ends of five disjoint intervals. The polynomial evaluated at $z=8d$ is
$$
\begin{aligned}
\det(zI-8B)={}&z(z+2)^2(z+1)^2-128(z+2)^2(z+1)-128z(z+1)(z+2)\\
&-64\ell^2 z(z+1)^2+128^2(1-s^2)(z+2)+8192\ell^2(z+1).
\end{aligned}
$$
For each trial energy, using the upper endpoint for $d$ and $v=0$ gives a lower phase bound. The opposite choices give an upper bound. Integer square roots bound the radicals on a $10^{-9}$ grid. For an arctangent argument $r>1/2$, use $\pi/4+\arctan((r-1)/(r+1))$. The reduced argument has magnitude at most $1/2$. Six terms of the alternating series have error at most $|r_{\rm red}|^{13}/13$. Use $3.1415926<\pi<3.1415927$.

At every endpoint the bounds lie strictly between the same consecutive integers for each active well. Each disjoint interval increases the count by one in its assigned parity. The counts stay fixed in the intervening gaps and the final counts agree with those at $-1.097$. Thus the floating-point proposals need no prior accuracy guarantee.

## Broad packet edges

At the broad packet edges $E=4.98,5.02$, the upper limits for $\beta$ are $-1.145,-1.105$. In table order, the pairs of total counts are $(13,13),(14,14),(16,17),(20,21)$. Both limits are more than $0.0001$ from every eigenvalue in each case. The scalar brackets alone settle all but the last level for $(s,\ell)=(0.25,0)$.

For this exception let $u$ be a real unit eigenvector for the second interior eigenvalue $d$. Its last component vanishes since $\ell=0$ and $d<-1$. The first and third rows (using one-based subscripts for this equation) of $Bu=du$ give
$$
[d(d+1/8)-2]u_1=u_2/2.
$$
The enclosure for $d$ puts the coefficient of $u_1$ strictly between $-3/8$ and zero. Hence the weight in the $N=2$ subspace is at most $9/25$. With $A=I-N/8$ this gives
$$
\frac{41}{50}\,u^TA^{-1}u\le
\frac{41}{50}\left(\frac{9/25}{3/4}+\frac{16/25}{7/8}\right)<1.
$$
Weighted Cauchy-Schwarz now gives $-I+(41/50)uu^T\le -N/8$. This lower exterior comparison still commutes with $B$ and has all thresholds above $b=-1.1049$. Use $v=-9/50$ for the second interior eigenvector and $v=-1$ for the others. At $b$ the resulting phase bounds and the original upper comparison agree on nine even and eight odd states. This raises the certified lower endpoint for the final even level to $-1.1049$, strictly above the broad cutoff.

## Matching and expectations

Let $U$ be real orthogonal with $U^TBU=\operatorname{diag}(d_i)$. For $q_i^2=M(\beta-d_i)$ use $f_i(t)=\cos(q_it)$ for even states and $f_i(t)=\sin(q_it)/q_i$ for odd states, with continuation to imaginary or zero $q_i$. Scale each column by $\exp(-a\operatorname{Im}q_i)$ for numerical stability. On $0\le t\le a$ the solution is $y=U\operatorname{diag}(f_i)c$. Write $b=y(a)$ and $\kappa_n=\sqrt{M(-N_{nn}/8-\beta)}$. For $t>a$ use $y_n(t)=b_n e^{-\kappa_n(t-a)}$. Continuity of the derivative gives
$$
\left[ U\operatorname{diag}(f_i'(a))+
\operatorname{diag}(\kappa_n) U\operatorname{diag}(f_i(a))\right]c=0.
$$
The code solves for a determinant zero in each scalar bracket and takes the last right singular vector for $c$.

Define $G_{ij}=\int_0^a f_i f_j\,dt$. For $i\ne j$ the Wronskian gives
$$
G_{ij}=\frac{f_i(a)f'_j(a)-f'_i(a)f_j(a)}{q_i^2-q_j^2}.
$$
The diagonal and derivative integrals use $a/2\pm\sin(2q_i a)/(4q_i)$ for the unscaled cosine and sine squares. Set $\rho=U\operatorname{diag}(c)G\operatorname{diag}(c)U^T$, $p_n=b_n^2/(2\kappa_n)$ and $m=\operatorname{tr}\rho+\sum_n p_n$. Both halves contribute equally, giving full squared norm $2m$. The outputs are
$$
T=\frac{\sum_i c_i^2\int_0^a(f'_i)^2\,dt+\sum_n\kappa_n^2 p_n}{M m},\quad
\langle N\rangle=\frac{\sum_n N_{nn}(\rho_{nn}+p_n)}{m},\quad
V=\frac{\operatorname{tr}(W\rho)}{m}.
$$
The program checks $\beta=T-\langle N\rangle/8+V$ and the virial relation $2T=-a b^TWb/m$ from the two steps of $\chi W$. The calculation uses analytic spatial functions and integrals throughout. Run `python states.py` with NumPy and SciPy to check the intervals and print all modes in energy order within each row.
