# How closely can the corrected source follow the target?

[Study](../README.md) · [Integer checks](upper.py) · [Source profiles](../lower/lower.py) · [Angular law and capacity](../capacity/capacity.md)

The corrected positive feed has the following **upper bounds** on mean angular error, weighted by emitted power from age 0.52 through 0.80. Each entry is in parts per million of total variation. The combined column applies to the actual mixture of equal outgoing powers. The bounds compare directions at the source. They give no estimate of the flux error in a particular exposure at the receiver.

| Wider history | Shorter lifetime | Short branch | Long branch | Combined |
|---|---:|---:|---:|---:|
| A | 0.00010 | 8.21 | 50.22 | 29.22 |
| A | 0.00016 | 28.71 | 150.12 | 89.42 |
| B | 0.00010 | 16.02 | 90.62 | 53.32 |
| B | 0.00016 | 53.27 | 254.81 | 154.04 |

## From negative input to angular error

Use full-power normalization in one branch of lifetime $T$. For target $F=J\rho_s$ with $\int\rho_s\,dq=1$ set $g_T=F+T\partial_s F$ at fixed angle and $N_T=\int[-g_T]_+\,dq$. The normalized clipped input $h_T$ restores the integral of $g_T$ after removing its negative part. Thus
$$
 \tfrac12\int|h_T-g_T|\,dq=N_T .
$$
Removing the negative part adds $N_T$ to the integral and reducing the positive part removes $N_T$. The corrected output $Y_T$ obeys $T\partial_sY_T+Y_T=h_T$ and has total $J$. Let $E_T=\tfrac12\int|Y_T-F|\,dq$. This equals $J$ times the total variation distance of the normalized distributions. When the initial profile matches at $a=0.52$, the positive exponential response gives
$$
 E_T(s)\le\int_a^s \frac{e^{-(s-r)/T}}T N_T(r)\,dr,\qquad
 \int_a^b E_T\,ds\le\int_a^b(1-e^{-(b-r)/T})N_T(r)\,dr
 \le\int_a^b N_T(r)\,dr ,
$$
where $b=0.80$. The certificate uses the last inequality. Divide by $\int_a^b J\,ds$ to obtain the weighted mean. Convexity bounds the combined distance by the average of the two branch distances. The table rounds each bound up separately.

## An analytical upper envelope for the clipped power

Let $p=f'/f$, $j=J'/J$ and $G(v)=v+[v^{1/3}+1-(1-v)^{1/3}]/8$. Measure the quantile $v\in(0,1/2]$ from either edge of the target. Use the inward speed $r=\ell'/f$ for the lower edge and $r=-\ell'/f-5p/4$ for the upper edge. Differentiation at fixed $q$ gives the [signed input](../../HDBLAST_RADIATION_STORAGE_20261226/obstruction/obstruction.md) per unit $dv$ divided by $J$ on that half,
$$
 1+Tj-Tp-TH(v)(r+pG(v)),\qquad H=-G''/(G')^2\ge0 .
$$
Write $x=v^{1/3}$. Since $1-(1-v)^{1/3}\le v$,
$$
 G\le x(1+9x^2)/8,\quad G'\ge(1+25x^2)/(24x^2),\quad
 -G''\le1/(36x^5).
$$
In particular $H\le16/[x(1+25x^2)^2]$ and $HG\le2$. Using $j\ge-2.56$ and $0\le p<3.84$, the signed input per unit quantile in these units is bounded below by
$$
 B-\frac{16T[r]_+}{x(1+25x^2)^2},\qquad B=1-14.08T>0 .
$$
Before steering neither edge recedes. Thus the exact signed input is already nonnegative, so the initially empty branches match at $a$. At any one time at most one edge has positive inward speed because the sum of both speeds is $-5p/4$.

Let $R$ bound the positive part of either speed throughout a time cell. The negative part of the last lower bound with $R$ substituted bounds the needed clipping per unit quantile. Integrate using $dv=3x^2dx$ and extend the nonnegative integrand to all $x\ge0$. Its positive region ends at the unique nonnegative root $X$ of
$$
 X(1+25X^2)^2=16TR/B.
$$
Consequently
$$
 \frac{N_T}{J}\le \frac{24TR X^2}{1+25X^2}-B X^3
 =\frac B2 X^3(1+75X^2).
$$
This is zero when $R=0$. The right side increases with $X$, so a single upper bound on the root suffices.

## Verification over the full source interval

Run **python3 -IB upper.py**. It uses the same [time-cell enclosures](../lower/lower.md#enclosure-of-the-profiles) as the lower bound. For each of the 14,000 cells of length $1/50000$ take the larger of zero and the two upper inward edge velocities, then divide by a positive lower bound for $f$. The two edges can exchange roles inside a cell. The maximum still bounds the sole possible contribution at every instant.

The program bisects the increasing root polynomial using exact integer comparisons at multiples of $10^{-8}$, checking first that $X\le1$. It multiplies each upper bound by the upper endpoint for $J$ and the cell duration, sums, and divides by a lower enclosure of $\Sigma(a)-\Sigma(b)$. All arithmetic up to the final displayed rounding uses integers. The angular integral uses the analytical envelope, so the result needs neither angular sampling nor a convergence extrapolation.
