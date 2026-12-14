# A timing test using two receivers

In the [archived model](../HDBLAST_ECHO_GEOMETRY_20261213/README.md), the time between two **geometric first arrivals** separates ten combinations of incident history and internal boundary. This holds even if the angular radius of the source varies by 5% around the test value. The nearest two intervals then lie only $2.35412\times10^{-10}$ apart in conformal time. The [wave onset](source.md) is very weak, so measuring such a separation remains an open problem.

## What to compare

Launch the probe at $s=3.4$ from a round cap of radius $\rho$. Keep the two receivers at $\alpha_n=1/47$ and $\alpha_f=5/47$ radians from its center on the same great circle. Let $q_i=\alpha_i-\rho$ be the distance from the nearest edge to receiver $i$. A shell light ray takes conformal time $q_i$. The fastest path allowed by the bulk metric takes time $L_i$ with $\Theta(L_i)=q_i$, where $\Theta$ denotes the [maximum angular reach](cones.md). Define the lead $\Delta_i=q_i-L_i$. For the nominal radius $.4/47$, the two edge distances are $3/235$ and $23/235$.

Suppose the first arrivals have synchronized conformal clock readings $x_n,x_f$. Consider

$$
 D_{\rm time}=\Delta_f-\Delta_n
   =\frac{4}{47}-(x_f-x_n).
$$

The common emission reading and the explicit radius term cancel in this expression. The predicted leads still depend on the background at launch and on both edge distances. A shell light front alone gives zero. The [earlier polarization ratio](../HDBLAST_FIRST_SIGNAL_20261214/README.md) is a separate diagnostic.

In the table, every endpoint is multiplied by $10^9$. The history label is the first number in the archived case identifier. Each row pools both input grids and both solver refinements. For a given sign the partial family pools $|R|\in[.299,.300]\cup[.310,.316]$, where $R$ is the internal reflection amplitude.

| Internal boundary | History | $10^9 D_{\rm time}$ at $.4/47$ | $10^9 D_{\rm time}$ throughout $[.38/47,.42/47]$ |
| --- | ---: | ---: | ---: |
| Fixed | 1 | 4.255431–4.498488 | 4.200784–4.556819 |
| Fixed | 0 | 4.899059–5.192532 | 4.836246–5.259748 |
| Negative partial | 1 | 7.692733–8.063274 | 7.589738–8.172129 |
| Negative partial | 0 | 8.751127–9.152274 | 8.634112–9.275682 |
| Matched | 1 | 10.514150–10.940469 | 10.371522–11.089966 |
| Matched | 0 | 11.957932–12.418197 | 11.795943–12.587666 |
| Positive partial | 1 | 14.124770–15.430711 | 13.931283–15.643591 |
| Positive partial | 0 | 16.099186–17.558611 | 15.879003–17.800472 |
| Free | 1 | 28.191124–30.700673 | 27.799187–31.129755 |
| Free | 0 | 32.434077–35.205115 | 31.984209–35.696047 |

For the nominal radius, the smallest gap is $4.00571\times10^{-10}$. Allowing the radius range, any total additive error strictly below $1.17706\times10^{-10}$ in the inferred difference preserves disjointness after widening the intervals. This is half the smallest gap **in the last column**. An actual experiment must include errors in angular positions, conversion from proper to conformal time, clock synchronization, source calibration and identifying the first arrivals. The table assumes the stated positions, geometry, launch epoch and common circular edge. It provides no instrument model. A finite threshold can introduce different delays at the two receivers. Other histories, source shapes or propagation laws may give the same timing.

## Exact rational calculation

The [calculation](enclosure.py) reads the [archived intervals](../HDBLAST_ECHO_GEOMETRY_20261213/windows.csv) and verifies their SHA-256 digest. It uses outward decimal bounds produced by the [earlier interval solver](../HDBLAST_ECHO_GEOMETRY_20261213/partial.py). Its conclusions are conditional on those enclosures, the [background assumptions](../HDBLAST_FINITE_CHANNEL_20261213/enclosures.md) and the matched causal geometry of [cones.md](cones.md). No ray integration or field simulation enters this table.

**Locate the landing.** For one receiver write $q$ for the distance. Denote the bounds on $A$ in the full selected window by $a_*,b$. Use $s=3.4$ to $3.5$ in the near case and $3.4$ to $3.9$ in the far case. By the [fixed-position argument](../HDBLAST_FIRST_SIGNAL_20261214/fixed.md), the solution has

$$
 L_- = q-.042 b^2 q^3 \le L < q .
$$

Extending an optimal path by a shell light ray increases the reach by at least the added duration. Thus $\Theta$ is strictly increasing and $q-L(q)$ is nondecreasing. The earlier existence and continuity argument applies throughout the selected windows. To cover every allowed radius use the two extreme $q$ values for **each** individual lead, then subtract intervals. This avoids assuming monotonicity of their difference.

**Split the flight.** The conformal panel width is $d=.1/a_0$ where $4.699999\le a_0\le4.7$ as in the [earlier calculation](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md). Denote the resulting bounds by $d_-,d_+$. There are $n=1$ or $5$ panels. The code checks $(n-1)d_+<L_-<q<nd_-$ for every distance tested. Use $[d_-,d_+]$ for each of the first $n-1$ widths and

$$
 [L_--(n-1)d_+,\ q-(n-1)d_-]
$$

for the last. Intersect the full-window bounds on $A$ with each panel's bounds. The two flights of duration $L$ and $q$ both end in the last panel. Multiplying the conformal lead interval by the bounds on shell radius $a$ there encloses the receiver's proper lead $\int_L^q a(x)\,dx$.

**Eliminate the exponentials.** With $I(x)=\int_0^x A$ and $U$ from Section 3 of [cones.md](cones.md), put $F=U^2-L^2$. Then

$$
 F = \int_0^L\int_0^L \big[\cosh(I(v)-I(u))-1\big]\,du\,dv .
$$

For either piecewise constant envelope write $m_j=\int_0^L I(x)^j dx$ using its own panel widths. A panel with value $c>0$ and cumulative endpoints $I_0,I_1$ contributes $(I_1^{j+1}-I_0^{j+1})/[c(j+1)]$. The second and fourth degree terms of the integral are

$$
 V_2=m_0m_2-m_1^2,\qquad
 V_4=(m_0m_4-4m_1m_3+3m_2^2)/12 .
$$

Each term is nondecreasing in every positive panel width and coefficient. To see this, parameterize both points by their panel indices and fractional positions. The integral of $A$ between them is bounded by sums of nonnegative fractions of width times amplitude. Each envelope sum increases with these factors, and the area element includes the product of the two widths. This reasoning bounds the **integrals of even powers of differences** even though the moment formulas contain subtractions. Use all lower endpoints for $V_j^-$ and all upper endpoints for $V_j^+$. On the actual flight $|I(v)-I(u)|\le bq$. The ratio of successive terms starting at degree four is at most $(bq)^2/30$. Hence

$$
 F_- = V_2^-+V_4^-\le F\le
 V_2^++\frac{V_4^+}{1-(bq)^2/30}=F_+ .
$$

**Invert the bound.** Since $U-L=F/(U+L)$, its upper bound is $E=F_+/(2L_-)$. The denominator satisfies $U+L\le 2q+E$. The fifth-order geometric estimate in [cones.md](cones.md) now gives

$$
 \frac{F_-}{2q+E}-.0077 b^2q^5 \le q-L \le E .
$$

All steps after reading the archive use rational arithmetic. The [56 output rows](enclosure.csv) give outward integer endpoints in units of $10^{-15}$. The near and far columns give nominal conformal leads, the proper columns give nominal proper leads in model time units, and the differential and robust columns give the two timing intervals tabulated above. The last two columns give lower bounds on $1000$ times the ratio of the older cubic interval width to the new interval width before rounding. The comparison uses the same edge distance and full window in both estimates, with the older interval $[.041 a_*^2 L_-^3,.042 b^2q^3]$. Every near interval improves by a factor of at least $1.270$ and every far interval by at least $3.023$.
