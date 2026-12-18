# An exact bound for the simple cubic return integral

Let $A$ be adjacency on $\mathbb Z^3$ with six unit bonds per site, $u$ the unit vector at the origin and $\mu$ the spectral probability measure of $A$ at $u$. In this normalization the Watson integral satisfies

$$
 1.516386059146 < W=\int_{-6}^6\frac{d\mu(a)}{1-a/6}
 < 1.516386059152.
$$

In particular $1.5<W<1.55$. For a relative kinetic operator $J(6-A)$, $J>0$, its local Green function approaching zero energy from below has limit $W/(6J)$. This is a scalar integral at a spectral edge. A bounded inverse at zero is unnecessary.

Run `python3 -I -B watson.py` in this directory. The [checker](watson.py) uses integers and rational arithmetic. The tail proof below also permits a short check with four nonconstant terms for the coarser inequalities.

## Return expansion

Changing sign on one sublattice conjugates $A$ to $-A$ and fixes $u$. Symmetry of $\mu$ therefore replaces the integrand by $1/(1-(a/6)^2)$ under integration. By monotone convergence,

$$
 W=\sum_{n\ge0}p_n,\qquad
 p_n=M_n/36^n,\qquad M_n=\langle u,A^{2n}u\rangle .
$$

Here $M_n$ counts closed walks of length $2n$. Opposite directions along each axis have equal counts. Choosing $n-k$ steps each way on the first axis, then summing over the other two axes, gives

$$
 M_n=\sum_{i+j+l=n}\frac{(2n)!}{(i!j!l!)^2}
 =\binom{2n}{n}m_n,\qquad
 m_n=\sum_{k=0}^n f(n,k),\qquad
 f(n,k)=\binom nk^2\binom{2k}k .
$$

The last formula uses $\sum_{i=0}^k\binom ki^2=\binom{2k}k$.

## Recurrence from a finite sum

For $n\ge2$ set $d=n-k$ and $F_k=k^3(3k-4n)f(n,k)$. Direct expansion gives

$$
 n^4-(10n^2-10n+3)d^2+9d^2(d-1)^2
 =2(2k+1)d^2(3k+3-4n)-k^3(3k-4n).
$$

Multiply by $f(n,k)$. The right side becomes $F_{k+1}-F_k$. Use $f(n-1,k)=d^2 f(n,k)/n^2$ and the corresponding formula with two decrements, interpreting binomial coefficients outside their range as zero. Summation from $0$ through $n$ has zero boundary terms and gives

$$
 n^2m_n=(10n^2-10n+3)m_{n-1}-9(n-1)^2m_{n-2}.
$$

Put $a_n=2(2n-1)(10n^2-10n+3)$ and $b_n=(n-1)(2n-1)(2n-3)$. Restoring the central binomial coefficient yields the exact integer recurrence

$$
 M_0=1,\quad M_1=6,\qquad
 n^3 M_n=a_n M_{n-1}-36 b_n M_{n-2}.
$$

## A rigorous tail from one return probability

For every $N\ge3$,

$$
 2Np_N \le \sum_{n>N}p_n \le \left(2N+\frac{3}{20N}\right)p_N .
 \tag{1}
$$

To prove this, let $r_n=p_n/p_{n-1}>0$. Then $r_n=H_n(r_{n-1})$ where

$$
 H_n(x)=\frac{a_n-b_n/x}{36n^3}
$$

is increasing on $x>0$. For $t=0$ or $3/20$ define

$$
 T_n(t)=2n+t/n,\qquad R_n(t)=\frac{T_{n-1}(t)}{1+T_n(t)}.
$$

The base case $R_3(0)<r_3<R_3(3/20)$ follows from $r_3=1860/(36\cdot90)$. For $n\ge4$ multiply $H_n(R_{n-1}(t))-R_n(t)$ by the positive denominator

$$
 36n^3(n-1)[2(n-2)^2+t][2n^2+n+t].
$$

The resulting polynomial at $t=0$ is

$$
 3n(n-1)(n-2)(8n^2-27n+7)>0.
$$

At $t=3/20$ it is

$$
 -\frac3{400}(3520n^4-13240n^3+11489n^2+619n-840)<0 .
$$

Both signs follow by grouping the two highest powers together. Hence $R_n(0)\le r_n\le R_n(3/20)$ by induction. The upper bound rearranges to

$$
 p_n\le T_{n-1}(3/20)p_{n-1}-T_n(3/20)p_n.
$$

Summing proves convergence and the upper half of (1). In addition $p_n$ decreases by its integral representation. A decreasing summable sequence satisfies $np_n\to0$ by considering the sum from $\lfloor n/2\rfloor$ to $n$. The lower ratio bound gives the reverse telescoping inequality with $t=0$. The terminal term therefore vanishes, proving the lower half of (1).

## Exact evaluation

For example $M_0,\ldots,M_4=1,6,90,1860,44730$. At $N=4$ the partial sum plus the bounds in (1) lies strictly between 1.515 and 1.517. For the quoted narrower interval the checker uses $N=8192$. It updates $S_n=36S_{n-1}+M_n$ starting at $S_0=1$, so $S_N/36^N$ is the partial sum. It adds (1) by exact arithmetic and compares against the displayed decimal rationals.

The checker also verifies the finite-sum polynomial identity at five distinct values per variable and both cleared ratio identities at nine values of $n$. These are exact identity checks because the degrees are at most four in each variable for the first identity and at most eight for the latter two. The signs for all $n\ge4$ use the factored expressions, independently of the number of terms evaluated.
