# Can one wavefront overtake another?

**The predicted order reverses between two observations.** In this version the second pulse starts slightly farther along the same great circle. Both have the same angular radius. The front from the later launch leads at the first observation, and the front from the earlier launch leads at the second. This prediction holds for all 56 archived parameter and refinement combinations at one common placement.

The test concerns the outward **edges of influence** along the chosen arc, with each pulse tracked separately. It uses two distinguishable weak probes or two repetitions on the same background. The two-shell-copy convention and [matched interior](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md) are unchanged. A physical measurement would need to distinguish the edges of very weak signals. No waveform simulation here resolves the reversal.

## A counterexample motivates the change

The [four-position test](fronts.md) with coincident source centers gives zero for any common shell speed depending only on time. A spatial variation can imitate the positive contrast. On the measured one-dimensional arc let a common speed be $c(\chi)=1+\kappa(\chi-\rho)$, so a shell front starting at $\rho$ advances by $(e^{\kappa L}-1)/\kappa$ after time $L$. For the original observation clocks $.056,.096$ and launch clocks $0,.030$, its contrast is

$$
 \frac{e^{.026\kappa}}{\kappa}
 (e^{.040\kappa}-1)(e^{.030\kappa}-1).
$$

This is a hypothetical propagation law, with speed above shell light speed on the outgoing arc. It demonstrates a degeneracy of the statistic. At $\kappa=1.5\times10^{-6}$ the value is below 1.89 nanoradians and at $1.5\times10^{-5}$ it exceeds 17.72 nanoradians. The inequalities follow from $x\le e^x-1\le xe^x$ for $x\ge0$ and $e^y\le1/(1-y)$ for $0\le y<1$. By continuity it can match any **one scalar contrast** in the reported range. Matching all four positions is a different question.

## A test of order on a single path

Let $X_i(t)$ be the two signed angular positions, increasing outwards and measured from a common origin. Suppose the two outward fronts on this arc follow the same first-order local propagation law

$$
 \dot X_i=c(t,X_i).
$$

Allow arbitrary variation in time and position, subject to unique forward trajectories, for example a locally Lipschitz dependence on position with integrable Lipschitz bound. If one front moves from behind the other to ahead, continuity first forces a meeting. From that meeting the common equation has a unique continuation. They could not separate with reversed ordering. This argument is independent of the initial speed, source placement and any common strictly increasing change of time or angular coordinates.

In the five-dimensional geometry these are **projected** fronts. Their histories select different angles of incidence at the same shell event. At fixed emission clock $e$ the speed of the angular edge is $\Theta_f(e,f)$. The [strict mixed derivative](fronts.md) gives $\Theta_f(e_1,f)>\Theta_f(e_2,f)$ for $e_1<e_2<f$. Rotations of the round shell allow either center to be translated along the great circle without changing its reach. This leaves room for the earlier front to overtake the later one. The underlying causal rays obey ordinary local propagation in the bulk.

## One placement across all archived histories

Set the angular origin at the first center. Use the same comoving cap radius for both probes, nominally $.4/47$, and choose the following dimensionless conformal clocks relative to $s=3.4$.

| Quantity | Earlier pulse | Later pulse |
|---|---:|---:|
| Launch clock | 0 | 0.030 |
| Center along the arc, radians | 0 | 0.03000000214 |

Observe at $.036$ and $.096$. The first observation here is earlier than in the original comparison. Put $E(e,f)=\Theta(e,f)-(f-e)$. For a common cap radius the signed gap is

$$
 \begin{aligned}
 g(f)&=X_1(f)-X_2(f)\\
 &=E(0,f)-E(.030,f)-2.14\times10^{-9}.
 \end{aligned}
$$

The radius cancels exactly. The angular shift of the second center is the shell light distance between launches plus 2.14 nanoradians. The extra offset was chosen **after exploring these histories**. The first clock and offset are design choices. This is not a blind validation.

[order.py](order.py) uses the [panel bounds](enclosure.md) applied to both fixed durations at each observation. It subtracts opposite endpoints before rounding outwards to $10^{-15}$ radians. All 56 rows of [order.csv](order.csv) have the same two signs. Taking their outermost endpoints gives

| Clock | Signed gap in nanoradians | Front ahead |
|---|---:|---|
| 0.036 | −1.916239 to −0.547109 | Later |
| 0.096 | +0.543229 to +20.642923 | Earlier |

Continuity and the strict speed ordering give exactly one crossing between those clocks for each smooth model in the stated class. The position is far from angular wraparound. If both fronts instead move at shell light speed, the gap remains −2.14 nanoradians.

## What could defeat the test?

* A total error in each signed gap strictly below **0.543229 nanoradian** preserves both predicted signs. For position errors alone, independent worst-case bounds below 0.27 nanoradian per edge suffice. A placement error, unequal radii, timing errors converted to angles and threshold delays all consume that same allowance. A common additive shift of both positions at a given observation cancels.
* The observed order test itself only needs a secure reversal. The very precise placement above is what makes the model predict one across this input set. No physical apparatus, absolute length or clock in seconds has been supplied.
* A single local speed law is a restricted alternative. Distinct modes, direction-dependent motion, inhomogeneous transverse paths, dispersion, nonlocal response, history dependence or different probe interactions can also allow projected fronts to exchange order. In more than one spatial dimension, agreement of an angular coordinate alone need not identify a shared trajectory. A reversal would exclude the common single-path law under its assumptions. It would not measure the number of dimensions.
* The [compact source](source.md) has a very weak onset and needs an isolated, smooth, transverse first branch. A finite threshold can move in a different order from the true edges. The [wave calculation](direct.md) tests a single launch. Its grid is many orders of magnitude too coarse to resolve the predicted crossing. The order claim comes from causal geometry and conditional interval inputs, without an empirical detection.
