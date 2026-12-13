# A test with four required returns

## What is measured in the model?

Suppose that at time $s_0$ we can make a localized change on the shell. At $s_1$, how far away on the same shell could it have had an effect? Write $\Theta(s_0,s_1)$ for the supremum of shortest angular separations allowed by the specified causal paths. The contact radius is $a_0$, the clock obeys $ds=a_0\,dt/a(t)$ and shell light covers $\ell=(s_1-s_0)/a_0$. The [optical calculation](optics.md) bounds the additional angle $J=\Theta-\ell$.

Divide the flight at four equally spaced times in $s$, $q_i=s_0+i(s_1-s_0)/5$. Compare unrestricted travel to paths required to be **on the shell** at those times. Choose intermediate positions freely. Allow ideal changes of direction without waiting. Define
$$
 G(s_0,s_1)=\Theta(s_0,s_1)-\sum_{i=0}^4\Theta(q_i,q_{i+1})
            =J(s_0,s_1)-\sum_{i=0}^4 J(q_i,q_{i+1}).
$$
The constrained maximum equals the sum by the triangle inequality and rotational symmetry. Align five arbitrarily near-optimal arcs along the same great circle. All relevant sums are well below $\pi$. The baseline $\ell$ cancels. A continuous trajectory can leave the shell without returning at the scheduled times. A [concavity argument](optimum.md) shows why the optimum does so here.

For an intrinsic homogeneous and isotropic cone with any nonnegative local speed $c(t)$ the angular reach before wrapping is $\int c(t)\,dt/a(t)$. This is additive, so **$G=0$ even if that speed varies or exceeds one**. More generally, any path confined to the shell passes through shell points at the four times. Its total separation cannot exceed the sum of the maximum separations for the pieces if all states and starting locations along it are allowed. The argument concerns freely concatenable causal paths. A laboratory procedure that resets an internal state at each checkpoint could fail this assumption.

A positive $G$ tests the restriction to such paths. It does not count dimensions. A nonlocal response or a hidden route could do the same. Measuring separate pulse peaks does not measure these suprema. Identifying the predicted angular reach with a physical front requires localized controllable emission, coupling to and detection of the fastest mode, access to the relevant directions and independent geometry and clock calibration. A homogeneous change of the source alone cannot measure $G$.

## Two intervals with the same duration

Use the same shell solution for both tests and let
$$
 \Delta G=G(3.7,4.2)-G(1.5,2.0).
$$
The first echo can begin at $s=2$ and the second at $s=4$. The early interval ends at the first arrival. The late interval straddles the second. Both finish during contraction. These windows were selected during exploration.

For example, a fixed angular shortfall $\delta$ per measured flight would add $4\delta$ to $G$. It cancels in $\Delta G$. The same holds for a bias depending only on the length in $s$ if reproduced in both windows. A fixed delay in **proper time** need not give a fixed angular shortfall. In general a time-dependent source delay, receiver threshold or reset cost can imitate a change. With no propagation uncertainty beyond additive angular errors bounded by $\epsilon$ on each of the twelve measured separations, the worst-case total error is $12\epsilon$. This is a design calculation, without an instrument noise model.

## Results

All entries below are outward rounded bounds in nanoradians, $10^{-9}$ radians. They are enclosures over histories, without probability weights. Partial signs each combine $|R|\in[.299,.300]\cup[.310,.316]$. The final column pairs each record and reflection interval with itself **before** combining the answers.

| Channel | $G(1.5,2.0)$ | $G(3.7,4.2)$ | Paired change $\Delta G$ |
|---|---:|---:|---:|
| Fixed, $R=-1$ | 5.726 to 7.308 | 4.637 to 5.743 | −1.995 to −0.726 |
| Negative partial | 5.726 to 7.308 | 9.936 to 11.830 | 3.811 to 4.967 |
| Matched, $R=0$ | 5.726 to 7.308 | 14.387 to 16.934 | 8.262 to 10.070 |
| Positive partial | 5.726 to 7.308 | 20.058 to 24.934 | 13.934 to 18.071 |
| Free, $R=+1$ | 5.726 to 7.308 | 41.648 to 51.195 | 35.523 to 44.331 |

Every change differs from zero even allowing **0.72 nrad** of total error. For example, 0.06 nrad per angle suffices under the stated error model. If the geometry is given and only the five channel families compete, **1.64 nrad** of total error still leaves their change ranges disjoint. These are different questions. A matched channel has no reflected wave and still gives a positive gap and a nonzero change. The changing shell geometry itself contributes. The sign of the change alone cannot diagnose a turn.

For scale, in the late window the shell light angle is about 0.10638 rad. The entire angular advantage of an unrestricted bulk path for a negative partial reflection is only 10.36 to 12.32 nrad. These are angles along the unit spatial three-sphere of a modeled early universe. They are not apparent sizes on an observer's sky. Converting them to observed times or angles would require a scale, expansion history and transfer model.

## Reproduction and limits

* [partial.py](partial.py) instruments the adjacent [interval solver](../HDBLAST_FINITE_CHANNEL_20261213/enclose.cpp) with [whole-step bounds](windows.inc). Each window includes every numerical tube whose clock interval overlaps it. This can include a small piece outside the requested time range. All input files end before the first window. The solver verifies coverage through the last window and strict contraction there. Use the [signed energy bounds](charge.md) on physical histories and the exact constraint in [the bulk matching](gr.md).
* [windows.csv](windows.csv) records $A,M,a,B,Q$ for 61 windows per case and resolution. Here $A=3a(e+p)$, $Q$ covers $0\le y\le.01$. Each bound uses 12 decimal places outward. The header $a_0$ written as a decimal is read back as the original binary64 contact radius. The four input files describe two prescribed signals on two grids. Each uses seven reflection cases and both step sizes. There are 3,416 window records.
* [reach.py](reach.py) uses rational arithmetic on these bounds. It encloses each long flight both as a whole and using its five subintervals. For each record and solver resolution it subtracts the sum of the five upper bounds from the lower direct bound, and conversely. Hulls over records, parameter boxes and both resolutions give [reach.csv](reach.csv). All 28 overlapping windows of width 0.5 give $G>0$ in every case. The ten windows starting at $2.8,2.9,\ldots,3.7$ separate all five families by $G$. These overlapping tests are highly dependent. They are not ten independent experiments.
* [change.csv](change.csv) records the paired ranges in the last column. The unrounded calculations test the margins. Empty cells in the short rows of reach.csv indicate that no subdivision was tested. [Numerical ray integrations](rays.md) check the expected short-distance scaling on separate reduced solutions.

These comparisons assume the specified interior throughout each flight. They do not establish how an incoming signal was produced, how much energy reaches a detector, whether the shell subsequently reheats, or whether these paths describe our universe.
