# A finite limit on the return flight

[Coherent example and shell definitions](README.md) · [Exact arithmetic](cutoff.py) · [Study](../README.md)

**A mandatory flight of 0.000056 or longer violates the pressure reserve** for two equally powered branches with the stated coupling and rotation cap. This remains true with arbitrary initial fields, unlimited incident power, variable phases and any number of parallel rows. The [shorter coherent example](README.md) at $\pi/80000$ passes. These two tests leave a gap in flight time.

## Assumptions

Use the [same emitter](README.md), proper time, two lifetimes $T=0.00016,0.00032$ and internal radiation pressure $S/3$. Every return remains in a lossless line charged to $S$ for at least $D=0.000056$ before reuse or disposal. The two row outputs (outward and return) are a unitary rotation of a free amplitude (here $x-uh$) and $b h$, where $b^2=0.8$ and the row stores $T|h|^2$. The outward row of the unitary is $(d,c)$ with $|d|^2\le z=0.032$. This is a cap relative to each incident wave. No separate limit is imposed on direct power divided by net output.

Add powers over row labels, or allow a contraction of the outward amplitudes separately in each branch. Require the net outward powers $J/2,J/2$ and the specified total normal stress. The proof allows changes of angular pattern and redistribution between directions within this budget. The two lifetimes must retain their power labels. Early disposal, merging return fields in a way that reduces their total inventory or changing the line pressure requires a new calculation.

## One row

Write $y,r$ for the outward and return amplitudes. Inverting the unitary gives
$$
 \sqrt{1-z}|y|\le |c||y|\le b|h|+\sqrt z |r|.
$$
By weighted Cauchy–Schwarz, for any $u>0$,
$$
 T|h|^2+u|r|^2\ge F_T(u)|y|^2,\qquad
 F_T(u)=\frac{(1-z)Tu}{0.8u+zT}.
$$
This holds for arbitrarily large fields and any smaller rotation coefficient. It also applies to mean squares. Set $F_T(0)=0$.

## Counting line energy without a steady-state approximation

Let $s_0=0.10001$, $L=0.002$, $t=(s-s_0)/L$, $w(t)=30t^2(1-t)^2$, and $C(t)=10t^3-15t^4+6t^5$. Here $w=C'$ denotes only the integration weight. Consider
$$
 I=\int_0^1 w(t)\frac{S(s_0+Lt)}{J(s_0+Lt)}\,dt .
$$
The power $J$ may be the unsmoothed target or a fixed positive average of unit mass over delays from zero to $\delta=0.00001$. In either case $0\le(\log J)'\le0.53$ on this interval. A watt returned at $s$ contributes to the line until at least $s+D$. Discard initial line energy and truncate at $s_0+L$. Exchanging the order of integration, the coefficient of return power relative to that of the resonator energy at $s$ is at least
$$
 u(t)=(1-0.53D)L\frac{C(\min(1,t+D/L))-C(t)}{w(t)},\qquad 0<t<1 .
$$
Indeed $J(s)/J(s+r)\ge1-0.53D$ for delays $0\le r\le D$ in the interval. All discarded inventory is nonnegative. Applying the row bound and summing gives
$$
 I\ge\int_0^1 w(t)\frac{F_{0.00016}(u(t))+F_{0.00032}(u(t))}{2}\,dt
 >0.00024420 .
$$
The ratio $w(t+r)/w(t)$ decreases for any fixed $r\ge0$ by log concavity, with zero extension beyond one. Hence $u$ decreases, and each $F_T$ increases in $u$. The checker uses 4096 right endpoints with exact cell masses from $C$, taking the last cost as zero. The bound holds even if the mixer settings change throughout a single flight.

## Pressure ceiling in the same interval

Use the [unsmoothed shell variables](README.md) $\Sigma$, $j=\Sigma(g-8\Sigma)$ and $\bar D$, and brackets for the common average. Then $J=\langle j\rangle$. For the prescribed normal stress the averaged junction gives
$$
 \frac SJ\le 3\left[K(\langle\Sigma\rangle)
   \frac{\langle j\bar D\rangle+8\operatorname{Var}(\Sigma)}{J}
        -\frac{5\times10^{-6}}J\right].
$$
The variance follows by subtracting $\langle j\rangle$ from $j(\langle\Sigma\rangle)$. Since $j<0.205$, it is at most $(0.205\delta)^2$.

Write $h_0=s-s_0$. At age 0.10, where effective age is 0.05, the checker bounds $K<0.219703$, $0.1958<j<0.195818$ and $f<0.00005138$. Throughout the sampled ages $0.10$ through $0.10201$, $0<16\Sigma-g<0.53$ and $0<f'/f<3.08$. Since the earliest contributing age is $0.10+h_0$, $\Sigma$ has fallen by at least $0.1958h_0$ from its value at 0.10. This gives the bounds below.
$$
 K(\langle\Sigma\rangle)\le0.219703(1-0.49h_0),\qquad
 \frac1J\ge\frac{1-0.53(h_0+\delta)}{0.195818}.
$$
The first follows from $K=e/[6(A_0-2e\Sigma)]$ with a denominator increasing by a factor at least $1+0.50h_0$.

For each target quantile, $q^{2/3}<0.002$ and the local deficit $d_q=1-\sqrt{1-q^{2/3}}$ satisfies $q d_q'/d_q=(1+1/\sqrt{1-q^{2/3}})/3$, with the prime here denoting differentiation in $q$. Thus $(\log\bar D)'<2.06$ in time. A 40,000-cell upper sum at width 0.00005138 gives initial deficit below 0.00048564. The exponential lies below its secant on this short interval, giving
$$
 \langle j\bar D\rangle/J\le0.00048564[1+2.07(h_0+\delta)] .
$$
Drop the negative quadratic cross term in the product with the $K$ bound. The weight integrates to one and its mean $h_0$ is $L/2$. Substitution gives **$I<0.00024405$**, contradicting the required lower bound.

Run `python3 -IB cutoff.py`. The checker uses rational numbers, integer root bounds and positive exponential series through degree 15 with twice the first omitted term as an upper bound on the tail. The exclusion concerns the specified pressure law and paths. It does not establish a physical flight length or a thermal source.
