# Timing the growth and measuring the net input

Use the [growth comparison](onset.md) through the first $W=10^{-7}$ and the additional estimate $|y|\le1.08(W+10^{-21})$ from the [relative energy calculation](relative.md). Here $W=\int_0^\eta |g||x|\,ds$ measures the magnitude of the drive. The quantity $\int_0^\eta g x\cdot y\,ds$ measures signed energy input from the scalar into the wave equations. These two integrals have different units.

| Target $W$ | First hit later than | First hit by, any seed | First hit by, pure short seed |
|---:|---:|---:|---:|
| $10^{-9}$ | 198000 | 412000 | 253000 |
| $10^{-8}$ | 224000 | 479000 | 285000 |
| $10^{-7}$ | 249000 | 547000 | 316000 |

Times are conformal. The limits apply to both incident signals and both resolutions, using the conditions of the two linked estimates. These are first crossings on the growing part of the history. They do not locate the maximum of the electric field. The [checker](window.py) verifies all the arithmetic margins.

## Earliest possible crossings

Set $w=W+\epsilon$, $\epsilon=10^{-21}$, and $B_*=1.08(5.65\times10^{-9})$. From $\eta_0=20000$ onward, on each conformal bin of the [growth calculation](onset.md), the pair $(|x|,w)$ satisfies
$$
 |x|'\le B_*w,\qquad w'=g|x|\le g_{\rm upper}|x|.
$$
At $\eta_0$, $|x|<3.85\times10^{-18}$ and $W<851(3.85\times10^{-18})$. For a bin of length $h=1000$ put $u=h B_*$, $v=h g_{\rm upper}$, $q=uv<.012$. The positive matrix exponential for this comparison has diagonal $\cosh\sqrt q$ and off-diagonal entries $u,v$ times $\sinh(\sqrt q)/\sqrt q$. Replacing those two functions by
$$
 1+\frac q2+\frac{q^2}{24(1-q/30)},\qquad
 1+\frac q6+\frac{q^2}{120(1-q/42)}
$$
respectively overestimates them by the geometric tail bound. Both coordinates are rounded upward to multiples of $10^{-40}$ after every bin. The upper comparison has increasing coordinates within each bin. As long as the upper second coordinate at its end stays below the target, a first hit anywhere in that bin is impossible. The earliest limits in the table take the worst case over the four files.

## How long is the field present?

Let $\tau$ be the first hit of $W=10^{-7}$. On the entire interval of 5000 units immediately preceding $\tau$, one fixed projection of the electric field is strictly positive. In particular this is a finite-duration signal, even though the exact pulse shape is unknown.

To see this, set $r=|x|/w$. All four scalar enclosures give $g>1$ from $\eta=200000$ onward. Thus $r'\le B_*-r^2$. Taking $\alpha_*=.0000782>\sqrt{B_*}$ and comparing with the solution starting from an infinite upper value gives
$$
 r(\eta)\le\alpha_*\coth\big(\alpha_*(\eta-200000)\big)<.000079
 \qquad (\eta\ge240000).
$$
Indeed the right side solves the comparison equation with constant term $\alpha_*^2$ and exceeds any finite initial trajectory sufficiently close to $200000$. For the numerical bound use $e^6>400$. Consequently $|x|<7.91\times10^{-12}$ from $240000$ through $\tau$ and $w'/w=gr<.000148$, using $|g|<1.87$ from the [finite shell estimate](../HDBLAST_INITIAL_STATE_20261213/logshell.md). Since $\tau>249000$, for any $s\in[\tau-5000,\tau]$ we have
$$
 W(s)\ge (W(\tau)+\epsilon)e^{-.000148(\tau-s)}-\epsilon .
$$

Fix the unit direction $z=Z(\tau)/|Z(\tau)|$ of the integrated vector drive $Z=\int_0^\eta gx\,ds$. The angular estimate gives $|Z(\tau)|\ge W(\tau)/1.45$. The change in $Z$ from $s$ to $\tau$ has norm at most $W(\tau)-W(s)$. Applying the integrated error bound in [Section 2](onset.md) now gives
$$
 D_0\,z\cdot y(s)\ge (1/1.45-1) W(\tau)+.6999999 W(s)-1.01\times10^{-19}.
$$
All four lower bounds in the table follow using the degree-five Taylor polynomial as a lower estimate of the exponential and $0<D_0\le1$.

| Last conformal time units before the hit | Lower bound on $z\cdot y$ throughout |
|---:|---:|
| 5000 | $1.5\times10^{-9}$ |
| 1000 | $2.8\times10^{-8}$ |
| 600 | $3.25\times10^{-8}$ |
| 20 | $3.8\times10^{-8}$ |

The projected field is a linear combination of the two wave coefficients. A bound on it gives no pointwise lower bound at a spatial node of the waves.

## Net scalar input

The angular argument shows $x\cdot Z/|x|\ge X/M$ with $X=|Z|$, $M=1.45$ and the integrated error $|d|<\rho X$, $\rho=.436$. Hence for every $\eta\ge\eta_0$ through the hit,
$$
 \frac{x\cdot y}{|x|}\ge(1/M-\rho)X\ge
 \frac{1/M-\rho}{M} W > .1749 W .
$$
The scalar supplies energy to the wave equations throughout this interval. For $P(\eta)=\int_0^\eta g x\cdot y\,ds$ we have
$$
 .1749 W W'\le P'\le1.08(W+\epsilon)W'.
$$
At contact through $\eta_0$ the [early field estimate](../HDBLAST_AFTER_CONTACT_20261213/history.md) gives $|P(\eta_0)|\le4.5\times10^{-15}W(\eta_0)$. Integrating the inequalities and including this possible initial loss or gain gives, at the first hit of **each** target in the first table,
$$
 .0874 W^2<P<.5401 W^2,\qquad
 \frac{|y|^2/2}{P}>\frac{(.3889)^2}{2(.5401)}>.14 .
$$
In particular the net scalar input at $W=10^{-7}$ is between $8.74\times10^{-16}$ and $5.401\times10^{-15}$ in comoving energy units. The ratio uses the ordinary electric energy of the two waves at that instant. It is a comparison of two quantities, without assigning every part of the electric energy to a unique source. There can also be initial magnetic energy, work from the changing mass, and energy exchanged with the current. None of these estimates measures irreversible heat.
