# What label memory changes at long times

[Study guide](README.md) · [Exact checks](stationary.py) · [Massive B grid](../HDBLAST_TRANSFER_20261215/grid.md)

The two pairing rules use the same bath energies and the same numbers of bath states. They give **different stationary predictions even as the number of labels grows without bound**. Aligned pairings conserve the initial label. Refreshed pairings allow the system to sample all labels at a given energy.

All counts and energies are totals for the two initial donors. Write $N$ for pair count, $E$ for daughter energy including redirected particles, $L$ for donor energy lost and $W$ for energy drawn from the bath. Then $E=L+W$. Write $\Delta$ for scattering on minus off with the pairing rule held fixed.

**For every integer $n\ge16$**, both rules give positive stationary $\Delta N,\Delta E,\Delta L,\Delta W$. The bath supplies more than two thirds of the extra daughter energy under either rule. Refreshed pairings increase the scattering effect on $N$ by more than 0.003, on $E$ by more than 0.15 and on $W$ by more than 0.15 compared with aligned pairings. The effect on donor loss is also larger under refresh, with one exception. At $n=30$ it is smaller by about 0.001977. These statements concern stationary means. They do not determine how long relaxation takes.

| Initial labels $n$ | Pairing | $\Delta N$ | $\Delta E$ | $\Delta L$ | $\Delta W$ |
|---:|:---|---:|---:|---:|---:|
| 16 | Aligned | 0.091361 | 0.714295 | 0.222301 | 0.491995 |
| 16 | Refreshed | 0.096800 | 0.902347 | 0.225026 | 0.677322 |
| 30 | Aligned | 0.091695 | 0.712061 | 0.223380 | 0.488682 |
| 30 | Refreshed | 0.095246 | 0.882723 | 0.221403 | 0.661320 |
| 64 | Aligned | 0.091394 | 0.708517 | 0.222768 | 0.485749 |
| 64 | Refreshed | 0.097293 | 0.878748 | 0.228930 | 0.649818 |
| 400 | Aligned | 0.091017 | 0.706463 | 0.221876 | 0.484587 |
| 400 | Refreshed | 0.097104 | 0.880769 | 0.228279 | 0.652490 |
| Limit | Aligned | 0.090975 | 0.706659 | 0.221697 | 0.484962 |
| Limit | Refreshed | 0.097135 | 0.880926 | 0.228353 | 0.652573 |

## Stationary laws

Let $i$ label a grid configuration, $i_0$ the initial one and $\delta_i$ the free energy above the initial energy. Each of the $D_i$ bath states at configuration $i$ has energy exactly $20-\delta_i$, where
$$
 w_i=\left(\frac{20-\delta_i}{20}\right)^2,\qquad
 D_i=\left\lfloor n w_i+\tfrac12\right\rfloor .
$$
Equal energies use equal multiplicities. Here $D_{i_0}=n$ and every site has at least two labels for $n\ge16$. Take the initial bath label uniformly from $1,\ldots,n$. Since the total energy is fixed, $W_i=\delta_i$.

Use the population dynamics with symmetric edge factors $b_{ij}=2|h_{ij}|^2/(1+4|h_{ij}|^2)$ on the allowed graph. Only their positivity and symmetry enter the stationary calculation. The formulas also hold for any other positive symmetric factors on these same edges, provided each protocol uses its prescribed label transitions.

**Refreshed.** For a uniform new pairing at each attempt, the rate from $i$ to $j$ is $b_{ij}\min(1,D_j/D_i)$. Multiplying by $D_i$ gives the symmetric flux $b_{ij}\min(D_i,D_j)$. Thus the stationary mean of any observable $O$ on the component $G$ of $i_0$ is
$$
 B_n(O)=\frac{\sum_{i\in G}D_i O_i}{\sum_{i\in G}D_i}.
$$
Its limit $B_\infty$ replaces $D_i$ by $w_i$.

**Aligned.** At a fixed initial label $\ell$, only vertices with $D_i\ge\ell$ are available. Let $G_\ell$ be the connected component containing $i_0$ among them. The restricted rates are symmetric, so each label has a uniform stationary law on its own component. Averaging over initial labels gives
$$
 A_n(O)=\frac1n\sum_{\ell=1}^n
 \frac{\sum_{i\in G_\ell} O_i}{|G_\ell|}.
$$
Each label receives the same initial probability regardless of component size. Labels above $n$ have no initial weight and cannot be reached by this rule.

On the B grid the sites of nonpositive detuning are connected within $G$. Every site of positive detuning in $G$ has a neighbor of strictly smaller detuning. These properties are checked for both graphs. Thus every eligible site in $G$ can reach the initial site without exceeding the cutoff in detuning. In particular,
$$
 G_\ell=\{i\in G:w_i\ge(\ell-1/2)/n\}.
$$
Let $F_O(x)$ be the uniform mean over $i\in G$ with $w_i\ge x$. Then $A_n$ is its midpoint sum, and $A_\infty=\int_0^1 F_O(x)\,dx$. This limit increases the degeneracy at fixed grid and fixed bath energy. The order here takes the stationary law first.

## Quantitative bounds for all multiplicities

Let $r$ bound the range of $O$ on $G$, $m=|G|$, $k$ the number of nonpositive detunings and $Z=\sum_{i\in G}w_i$.

Removing one site from a mean over $j$ sites changes it by at most $r/j$. Removing tied groups one member at a time can only enlarge the bound on total variation. A midpoint sum integrates a single step with error at most half a cell width times the jump. Consequently
$$
 |A_n-A_\infty|\le\frac{r}{2n}\sum_{j=k+1}^{m}\frac1j .
$$
For the refreshed mean use $|D_i/n-w_i|\le 1/(2n)$ and subtract $B_\infty$ from each observable before summing the changes in weights. This gives
$$
 |B_n-B_\infty|\le\frac{rm}{2nZ-m}.
$$

The following constants multiply $r/n$ for every $n\ge16$.

| Graph | $m$ | $k$ | $Z$ approximately | Aligned | Refreshed |
|:---|---:|---:|---:|---:|---:|
| Scattering off | 16 | 9 | 15.559384 | 0.28 | 0.54 |
| Scattering on | 331 | 123 | 258.737680 | 0.50 | 0.68 |

Run **python3 -I -B stationary.py** with the Python standard library. The script prints absolute means as well as the changes. It verifies the comparisons directly through $n=4095$, then uses the displayed bounds with $n=4096$ for the entire remaining range. For example, the four constants sum to 2. The difference of the two $\Delta L$ values is therefore within $2\cdot13/4096$ of its limiting value 0.006656 to the displayed precision. The strict inequalities use rational numbers, including the error allowances. The bath share test uses $\Delta W>2\Delta L$.

## Arithmetic and connectivity checks

The [integer grid](../HDBLAST_TRANSFER_20261215/grid_exact.py) supplies a scale $S=2^{80}$ and detunings with errors below $160/S$. Absolute observable errors are bounded by $320/S$. A detuning computed as zero is checked against the occupation labels. Each fermion then has momentum label of magnitude 3, with an absent or stationary boson. The exact mass choice puts this configuration at the starting energy. For each positive site the descending edge is checked with a margin above $320/S$.

The weights have errors below $32/S$ since $-7<\delta_i<13$. In the finite enumeration both ends of every weight enclosure round to the same multiplicity. Grouping sites by nominal weight and using cumulative sums evaluates all label averages without expanding the full bath. Direct searches for every initially occupied label cross-check both component formulas at $n=16,30,64,400$.

For the aligned limit, moving each threshold by at most $32/S$ affects a union of intervals of length at most $32m/S$. Multiplying by the observable range and adding the direct observable error bounds the resulting change. For the refreshed limit, normalizing the weights costs at most $2(32m/S)/Z$ in 1-norm. The script verifies that $10^{-16}$ covers each mean before decimal display. No assumption about the physical accuracy of the density of states or the rate law enters the rounding bounds.
