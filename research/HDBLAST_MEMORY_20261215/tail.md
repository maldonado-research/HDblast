# One crossing in the three finite examples

[Study](README.md) · [Integer and fraction checks](tail.py) · [Sparse cross-check](independent.py)

Opening the scattering channel increases the expected pair count $N$ and donor energy loss $L$ at **every positive time** in these six cases. The change in daughter energy $E_{\rm out}$ starts negative and crosses zero exactly once. Throughout $3.7\le t\le4$ it is positive with aligned labels and negative with fresh labels.

Each entry below is a lower endpoint. The unique positive zero lies strictly between that value and the value plus $10^{-9}$.

| Initial degeneracy $n$ | Aligned | Fresh |
|---:|---:|---:|
| 16 | 3.624092052 | 4.047302624 |
| 64 | 3.652341101 | 4.128172278 |
| 400 | 3.654994658 | 4.121401643 |

## From discrete steps to all times

For row generator $Q$ use $P=I+Q/2$. Each off-diagonal probability on a permitted aligned edge is $h^2/(1+4h^2)$. For fresh labels multiply by $\min(1,D_j/D_i)$. The script checks nonnegativity, row sums and detailed balance on each reachable component. Aligned dynamics use a separate component for each initial label, grouping identical layers with the correct multiplicities. Fresh dynamics use the single connected component of the starting vertex.

For observable $O$, let $d_k$ be the mean after $k$ steps with scattering minus the mean without it. Uniformization gives

$$
 \Delta O(t)=e^{-2t}\sum_{k\ge0} d_k (2t)^k/k! .
$$

Scattering needs two converted donors, so the coefficients through step two vanish. At step three a scatter can only replace a stay in a two-pair state. This leaves $N$ and $L$ unchanged. For both quantities the check gives $d_k>0$ from step four onward. For daughter energy it gives $d_k<0$ for $3\le k<j$ and $d_k>0$ for $k\ge j$, with $j=8$ for aligned and $j=9$ for fresh labels. Thus $e^{2t}\Delta E_{\rm out}(t)/(2t)^j$ is strictly increasing for $t>0$. Negative coefficients multiply negative powers, and positive coefficients multiply nonnegative powers. The endpoint tests then prove uniqueness.

## Forward error and the infinite tail

The [previous grid](../HDBLAST_TRANSFER_20261215/grid_exact.py) supplies amplitudes and energies at scale $S=2^{80}$. Every squared amplitude is an integer multiple of $1/2304$ from the grid weights. The script recovers that integer uniquely from the truncated square root. It allows $320/S$ error per energy observation or defect and verifies that both endpoints round to the same multiplicity.

Starting from unit mass, floor each transition flow separately to a multiple of $1/S$. Positivity makes the result $r_k$ a componentwise lower bound on the true distribution $p_k$. Its missing mass $e_k=1-\sum_i r_k(i)$ is nondecreasing, with $\|p_k-r_k\|_1=e_k$. Through step 200 the error in each mean is therefore at most $20e_{200}+320/S$ since the stored observables have magnitudes at most 20.

The stationary distribution $\pi$ on a reachable component is uniform for aligned labels and proportional to $D_i$ for fresh labels. At every step $k\ge200$, total variation contraction gives

$$
 \|p_k-\pi\|_{\rm TV}
 \le\frac{\|r_{200}-\pi\|_1+e_{200}}2 .
$$

Multiply by the observable range and add the energy error to enclose every later mean. Average these bounds with the original label weights before subtracting the unscattered values. This gives lower bounds of $0.08$, $0.64$ and $0.17$ for $d_k$ of $N,E_{\rm out},L$ respectively for all $k\ge200$.

For root isolation use rational Horner evaluation through step 200. At $0\le t\le5$ the omitted absolute sum before the exponential prefactor is at most $40\cdot10^{201}/201!$ by a geometric bound and $|d_k|\le20$. Every bisection decision clears both this bound and the propagated finite-step errors. The proof uses only these sizes and rates. Run `python3 -I -B tail.py` to reproduce it.
