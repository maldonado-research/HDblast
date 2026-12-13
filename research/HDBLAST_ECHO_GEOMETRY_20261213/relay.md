# Direct flights and five shorter arcs

Numerical shooting gives a positive difference between a single bulk flight and five flights required to meet the shell at four prescribed times. The gap grows from the early to the late window for both signs of partial reflection. All **136 comparisons** of individual gains, sums, gaps and changes fall inside the tabulated ranges for their reflection family.

These calculations use the [reduced shell](rays.md) with the scalar and internal channel, omitting the electromagnetic and charge sector. They sample $R=\pm.3$ at $m=.08$, $Z=1$ and $D=2$. The [interval analysis](test.md) covers a broader model and parameter sets. Agreement with its family ranges is a consistency check. The numerical shots alone cannot establish the enclosures or the optimality of the paths.

## Results

Each angle below is in nanoradians, using the finer incident grids. The early gap is identical for both signs because the first echo starts at the end of that flight. In the late window the second echo starts at the third checkpoint.

| Signal | $R$ | Early gap | Late direct gain | Late sum of five gains | Late gap | Change in gap |
|---|---:|---:|---:|---:|---:|---:|
| 0 | −.3 | 7.081903 | 12.147469 | .486623 | 11.660846 | 4.578943 |
| 0 | +.3 | 7.081903 | 24.407507 | .977940 | 23.429567 | 16.347665 |
| 1 | −.3 | 5.921819 | 10.746011 | .430481 | 10.315530 | 4.393711 |
| 1 | +.3 | 5.921819 | 21.578508 | .864690 | 20.713818 | 14.791999 |

For a shot from $s_i$ to $s_f$ let $j(s_i,s_f)$ be its angle minus shell light travel $(s_f-s_i)/a_0$. For $s_0=1.5$ or $3.7$ put $q_i=s_0+i/10$ and compute
$$
 g(s_0)=j(q_0,q_5)-\sum_{i=0}^4 j(q_i,q_{i+1}).
$$
The direct and five shorter shots share the same background. Intermediate landing angles add along one great circle with ideal redirection and zero waiting time. The paired change is $g(3.7)-g(1.5)$ on that same history. This uses the full finite flights, with no short-distance expansion.

## Reproduction

Run **python -I -B relay.py** from this directory. The [driver](relay.py) loads the digest-checked [ray solver](rays.py), verifies the [results](relay.csv) and compares each of eight rows with [reach.csv](reach.csv) and [change.csv](change.csv). Each window supplies six individual gains, the sum of the five short gains and the gap. The paired change adds one more comparison. The code reads the bounds only after solving all the trajectories. The smallest distance to a tabulated boundary exceeded .00109 nanoradians.

* Evolve each shell to $s=4.21$. Preserve the outgoing amplitude $P(s)=\alpha u-RP(s-2)$ and its derivative on each completed interval using the [channel solver](../HDBLAST_FINITE_CHANNEL_20261213/line.md). This includes the second return term in the force. Keep separate dense solution pieces at each return, at the corresponding copy of the input cutoff and at .05 after each return. Select each piece by the query clock without smoothing across the joins.
* For each flight shift the clock to its midpoint and use [both geodesic systems](rays.md), each with its own shooting root. Both methods check the inward side and $f>0$ at 99 interior probes. Use the integrated inverse-radius expression for the tabulated gains. Its alternate integral agreed within $2.6\times10^{-7}$ relative and direct physical-radius shooting within $6.0\times10^{-6}$ relative on the reference run.
* Replay the finer launch for $[3.7,4.2]$ and $[4,4.1]$ with classical fourth-order Runge–Kutta. Split at 4, at 4 plus the conformal input duration and at 4.05. Use 128 uniform steps in each piece. This forces sampling through the narrow second return. The final scaled radial offset $|X(1)|$ stayed below $3.2\times10^{-13}$ and the gains agreed with the adaptive integrations within $1.3\times10^{-10}$ relative.
* Refining both shell and geodesic solvers together changed each gain, sum, gap and paired change by less than $9.5\times10^{-9}$ relative. Changing the input grid from 8192 to 16384 changed them by less than $5.5\times10^{-5}$ relative. The two inputs are prescribed histories. No probability weights or measurement errors are inferred from these differences.
