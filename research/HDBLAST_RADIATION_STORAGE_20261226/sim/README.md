# Delayed rays in a shared gravitational field

[Study](../README.md) · [Source budget](../budget/budget.md) · [Code](propagate.py) · [Table](observations.csv) · [Independent solver](../retarded/README.md)

## From stored radiation to numerical rays

The two frequency classes contribute equal power at the outlet. The distribution of the earlier **injection time** $r$ in each class, conditional on release at $s>0$, has cumulative probability
$$
 F_{i,s}(r)=\frac{J(r)}{J(s)}\exp[-(s-r)/\tau_i],\qquad 0\le r\le s .
$$
Differentiation gives the input $(J+\tau_i J')/2$ at $r$ times the exponential release density, divided by output $J(s)/2$. Positivity follows from the launch derivative bound. There are no packets at $s=0$. For the initial zero-weight ray use the limiting angle. At zero lifetime take $r=s$.

At each release time, apply Gauss–Laguerre quadrature to $-\log F_{i,s}(r)$ with weight $\exp(-x)$ in each class. For each node solve for $r$ by bisection and pair it with every angular node. Evaluate the entire angular map at $r$, including width, taper and steering. Evaluate the metric, launch time, luminosity and gravitational mass loss at $s$. The distinction preserves the retarded angle without launching energy into the exterior early. Frequency only affects the internal release law. The exterior ray propagation is achromatic in geometric optics.

The program inserts the angular assignment into a temporary copy of the checked [source-label solver](../../HDBLAST_CAUSAL_STEERING_20261226/rays.cpp). Equal-angle initial fronts coincide across storage nodes. Each node carries constant power fraction, so the primitive of the mass loss is still its weight times the total loss. No independent spacetime is evolved for a frequency or direction. All rays on each side contribute to a common evolving metric. The two sides are identical, their normal forces on the receiver cancel, and their absorbed powers add. The wall has tension $9/8$ and the added component has pressure one third of its density. See the [field equations](../../HDBLAST_THERMAL_BANDS_20261226/flow.md) and [wall balance](../../HDBLAST_CAUSAL_STEERING_20261226/transport.md).

## Controls and measurements

The unsteered mode is 0. Modes 2 and 3 are the [wider controls A and B](../../HDBLAST_CAUSAL_STEERING_20261226/phase.md), respectively. Their steering relaxation time is 0.005 and their tap spacing is 0.06. Modes 4 and 5 are the shorter pair at zero steering relaxation and spacing 0.0237. Both pairs use amplitude 0.004, taper 1/8 and the same launch. The same reservoir law acts on the unsteered comparison. Changing the spacing and relaxation together does not isolate either effect.

For each integer $j$ from −100 to 25, integrate incident flux per area over the wall interval $[t_1+j/100,t_1+j/100+1]$ with $t_1=3.671418026706$. Stop at 226 boundaries and sum 100 consecutive increments using the surface balance. Check them separately against direct flux integration. A zero-energy radial marker starts the receiver clock. At the closing time of each window, cumulative input minus expansion work equals stored energy per unit solid angle.

The main table has 19 histories with 126 windows each. Columns specify shorter residence time, lag order per class, labels per unit emitter time, angular order, wall resolution, mode and start shift. They are followed by mean flux, cumulative energy input, expansion work, stored energy, inverse radius and minimum and maximum sampled injection-to-exterior labels at the wall. Those labels are release ages $s$, distinct from entry times $r$. The new labels run to 0.8. All closing values sampled here are below 0.70.

At positive residence the main grid uses 1,000 labels per time unit, 10 angular nodes, two lag nodes in each branch and wall resolution 96. The [refined table](refined.csv) repeats the unsteered and shorter pair at 0.00016 with 1,200 labels, 12 angular nodes, three lag nodes per branch and wall resolution 112. The zero-residence control uses 16 angular nodes without lag quadrature. It reproduces the previous original intervals to within $4\times10^{-9}$ fractionally.

For the 14 positive-residence settings compared to the independent fine retarded grid, the worst raw fractional discrepancy over seven fixed-exposure quantities was below $8.0\times10^{-8}$. Over all 1,008 shifted contrasts in the two passing settings, the largest absolute difference in dimensionless flux contrast was below $1.41\times10^{-6}$. These are empirical solver comparisons. They do not enclose all numerical errors. Reproduction commands are in [checks.md](../checks.md).
