# Can fixed flight times approximate exponential leakage?

[Study](../README.md) · [Arithmetic and small wave test](paths.py) · [Earlier source](../../HDBLAST_POSITIVE_TRACKING_20261227/README.md)

**Yes, if enough independent channels already carry the prescribed inputs.** For the [smoothed corrected feed](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) at width $d=10^{-5}$ and lifetimes $\tau=0.00016$, $2\tau=0.00032$, the following ideal delay network changes the **normalized distribution of outgoing directions** by less than 0.162 ppm in total variation at each age from 0.52 to 0.80. The comparison is to the smoothed exponential output. The total emitted power also changes slightly. We keep the input fixed.

## Physical assumptions and cost

Grant the two [carrier classes](../../HDBLAST_RADIATION_STORAGE_20261226/spectral.md) on separate, orthogonal rails at both ends. Within each class assume $M=2^{24}$ equal scalar species shares of the existing power at every angle and age. The same species can participate in both disjoint classes. Every member of an angular multiplet for a given species and class gets the same delay. This requires 16,777,216 different delays per class and potentially many copies of each line. The [power normalization](../../HDBLAST_THERMAL_BANDS_20261226/ports.md) fixes $N G_5 T_{\rm ref}^3$ at given scales. Having this many species $N$ could require a very different $G_5$. There is no added hot input or multiplication of the total power.

On a line of delay $l>0$, the matched two-port matrix in the $e^{-i\omega s}$ convention is
$$
 S_l(\omega)=e^{i\omega l}\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
It is unitary on real frequencies and translates the incoming field by $l$. It preserves the spectrum including any finite bandwidth, needs zero modulation work and produces no reflection. Set incident excess power on the reverse side to zero. Sum currents over the orthogonal outgoing channels. This avoids interference between different flight times even with long coherence times. At the level of prescribed intensities the resulting current is a mixture of delayed copies. The physical provision of orthogonal rails, their loading and their connection to exterior modes remain assumptions. An exact hard frequency splitter or a simultaneous sharp start and strict band limit cannot be inferred from this construction.

## Choice of delays

For each lifetime $T$ take $D=-T\log u$ with $u$ uniform on $(0,1)$. This gives an exponential delay. Divide the unit interval into $M$ equal cells and replace $D$ by its conditional mean $L$ on each. Assign one such $L$ to each species. Use the primitive $Tu(1-\log u)$ vanishing at zero. The longest delay is $T(1+\log M)$. Both laws have mean $T$, but an impulse into the lines has a last arrival.

On the first cell the variance is $T^2$ by exponential memorylessness. On cell $j=1,\ldots,M-1$ the range is $T\log(1+1/j)$. The standard deviation is at most half the range. Summing absolute deviations and variances gives
$$
 \mathbb E|D-L|\le \frac{T}{M}(1+\tfrac12\log M)\le l_1,\qquad
 \mathbb E(D-L)^2\le\frac{5T^2}{4M}\le l_2 .
$$
For the second bound use Cauchy–Schwarz on $\int_j^{j+1} dx/x$ to bound the squared logarithm by $1/[j(j+1)]$, then telescope. Evaluate $l_1,l_2$ at the larger $T$.

## Current and inventory bounds

Use the [pressure study's notation](../../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) and full-power normalization in each branch. Average the two results with equal weights. Write $P_T=J+TJ'$, $g_T=J\rho+T(J\rho)'$, $h_T=P_T[g_T]_+/\int[g_T]_+\,dq$ before smoothing. Currents have zero prehistory. Let $H_T=k_d*h_T$ use the earlier causal average and denote the actual total input by $P=\sum_T\int H_T\,dq/2$. Output density $Y$, total current $E$, normal momentum flux $C$ and stored energy per area $B$ are
$$
 Y(s,q)=\tfrac12\sum_T\mathbb E H_T(s-D,q),\quad
 E=\int Y\,dq,\quad C=\int \sqrt{1-q^{2/3}}\,Y\,dq,\quad
 B=\tfrac12\sum_T\mathbb E\int_{s-D}^s\int H_T(t,q)\,dq\,dt.
$$
Use $L$ in place of $D$ for the line network. Both obey $B'=P-E$. Since $\Sigma'=-E$ at fixed source radius and the initial states and feeds agree, **$\delta\Sigma=\delta B$** for line value minus exponential value. No assumption of identical output histories enters.

Here are details of the input regularity. Primes denote age derivatives. The [source bounds](../../HDBLAST_RADIATION_STORAGE_20261226/budget/budget.md) give $J=wJ_0$, $J_0'=JZ$, $Z=16\Sigma-g$, $J_0<0.205$, $|Z|<2.56$. Using $|w'|<16$, $|w''|\le50\pi^2$ gives $|J'|<4$ and $|J''|<130$ almost everywhere by differentiating $J'=w'J_0+wJZ$. Thus $P_T<0.207$ and $|P_T'|<4.1$. The [direction estimates](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) give $\|\rho'\|_1\le210$, $\|\rho''\|_1\le10^6$ in $dq$ during steering. Before steering the same formulas have $r=r'=0$, $|p|<4$, $|p'|<63$ from $p=w(3g/2-4\Sigma)$, and $|v|\le5$, sufficient for both bounds. Hence
$$
 \|g_T'\|_1\le4.1+(0.205+8T)210+0.205T\,10^6,\qquad
 \|h_T'\|_1\le4.1+2\|g_T'\|_1<232 .
$$
The positive part contracts differences. Differentiating its normalization costs at most another copy of the same norm because $\int[g_T]_+\,dq\ge P_T$. The zero-current limit is continuous. Smoothing preserves these Lipschitz bounds.

Consequently, uniformly through age 0.80,
$$
 \|\delta Y\|_1\le232 l_1<4.13\,10^{-8},\quad
 |\delta E|\le4.1 l_1<7.30\,10^{-10},\quad
 |\delta C|\le (4.1+0.0071\cdot232)l_1<1.1\,10^{-9}.
$$
The last estimate uses the cosine deficit below 0.0071 on all occupied angles. On the measurement interval the exponential $E>0.13$, so the TV difference after normalizing each output is at most $(\|\delta Y\|_1+|\delta E|)/(2E)$. For inventory expand the integral defining $B$ in the delay about $L$. The linear term averages to zero in each cell. The integrand's integrated power has slope bounded by 4.1, giving $|\delta B|\le4.1l_2/2<1.57\,10^{-14}$.

## Conditional pressure check

Keep the earlier surface law with radiation pressure $B/3$ and neglect line hardware mass and stress. For each history recompute $b=\sqrt{1+e^2}-2e\Sigma$, $K=e/(6b)$, $e=1.8$, $Q=2e/b$ and $J_0=\Sigma(g-8\Sigma)$. Then
$$
 V_*=K(J_0-C),\quad V=V_*-B/3,\quad U=\Sigma-V_*-2B/3,\quad
 p_e=\Sigma-2V_*,\quad V_*'=K(ZE-C')-QEV_* .
$$
Here $Z=16\Sigma-g$ uses each recomputed density. The smoothed exponential $\Sigma$ lies in $(0.064,0.203)$ and its perturbation is bounded by the inventory error. Thus $b>1.32$, $K<0.228$, $Q<2.73$, $|Z|<3$. The density derivatives of $K,Q$ are bounded by 0.62 and 8. Since $0\le J_0,E,C<0.207$, the product rule for differences gives
$$
 |\delta V_*|\le0.62(0.207)|\delta B|+0.228(3|\delta B|+|\delta C|)<3\,10^{-10}.
$$
The [previous reserve margin](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) exceeds $1.49\,10^{-7}$, so the line case retains **$V-5\,10^{-6}>1.48\,10^{-7}$**. The material energy stays positive. For the pressure rate, the unsmoothed normal flux difference obeys the same uniform bound as $\delta C$. Convolving with $k_d'$ of norm $4/d$ bounds $|\delta C'|$ by $(4/d)1.1\,10^{-9}$. Each $|C'|<6$ by the same input slope estimates. Substitution in $V_*'$ gives $|\delta V_*'|<0.00011$ and $|p_e'|<1.802$. These checks leave the inlet entropy and switching costs, the physical stress of the lines and the exterior transport open.

## Independent small example

Run **python3 -IB paths.py** here. The script checks the constants with rational arithmetic. Separately it sends a complex wave of amplitude $\sqrt2\sin(\pi s)e^{-73is}$ for $0<s<1$ through 64, 256 and 1,024 delays at $T=1$. It compares the resulting summed power to the analytic exponential convolution of $1-\cos(2\pi s)$ on that pulse. Across 181 sampled ages the maximum discrepancies are about 0.02533, 0.00636 and 0.00159. The script checks energy in flight plus escaped energy against cumulative incident energy. This example tests the wave routing with a finite-duration pulse. The large-count result follows from the inequalities.
