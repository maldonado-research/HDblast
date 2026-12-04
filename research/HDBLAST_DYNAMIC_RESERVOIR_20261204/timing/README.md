# Can the original scalar tell when the shell has grown large?

Both late preparations end with a scalar value $\phi$ that the center preparation had already visited soon after its bounce. This holds on each of the two numerical grids. On these inherited histories, a coupling gain $G(\phi)$ that is exactly off throughout the early center passage is also off at the late endpoints. A different time dependence in the driving fields can still produce different forces at the same gain. The result concerns a switch using only the instantaneous value of $\phi$. [Original histories](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json)

## Late excursion and steepness

From radius $a=60$ to the stopping radius $r\simeq120$, the expanding parent shell is in its force-free interval with $V=0.111$ and constant $P=a^3\dot\phi$. On this branch, for nonnegative bulk mass and wall energy density at least $V$, the Friedmann constraint gives $H^2\ge V(2+V)-1/a^2$. Define $H_{60}=\sqrt{V(2+V)-1/60^2}>0$. Since $d\phi/da=P/(a^4H)$, integration yields

$$
 |\phi(r)-\phi(60)|\le D=\frac{|P|}{3H_{60}}\left(60^{-3}-r^{-3}\right).
$$

$P$ fixes the sign of motion, so the whole interval lies between $\phi(r)$ and $\phi(r)-\mathrm{sgn}(P)D$. The parent calculation checks the force-free matter equations, expanding branch, bulk-mass sign and momentum conservation on the sampled history. The values below use the actual stopping radii in each record. Field intervals are rounded outward and derivative floors are rounded down. If a differentiable gain changes by 0.8 anywhere in this late interval, the mean value theorem gives $\max |G'|\ge 0.8/D$. [Parent plateau derivation](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.md) · [Parent interval data](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.json)

| Preparation | Grid | Direction | Enclosing late $\phi$ interval | Minimum peak absolute slope for a 10–90% change |
|---|---|---|---|---:|
| Center | Fourfold | Decreasing | 0.256527656 to 0.256529394 | 460,484 |
| Center | Eightfold | Decreasing | 0.256498894 to 0.256500632 | 460,497 |
| Positive half-angle | Fourfold | Increasing | 0.345180801 to 0.345182337 | 521,250 |
| Positive half-angle | Eightfold | Increasing | 0.345211192 to 0.345212728 | 521,249 |

The two grid intervals for the center preparation have a gap of $2.70\times10^{-5}$, and those for the positive half-angle preparation have a gap of $2.89\times10^{-5}$ to the quoted precision. A single fixed threshold for each preparation therefore misses the last doubling on at least one grid. These finite-grid gaps diagnose sensitivity of threshold selection. A continuum value would require additional convergence evidence. Moreover, one globally monotone gain cannot rise in time during this interval on both preparations on the same grid, because their fields move in opposite directions.

## The same field values occurred earlier

The table uses the **right** sample of the center bounce bracket and the **left** sample of its next upward crossing of the transition at $\phi=0.36$. These are two recorded states strictly ordered in time. The values shown below are approximate. The replay tests containment using their stored full precision.

| Grid | Early shell times | Early radii | $\phi$ before and after the earlier passage |
|---|---|---|---|
| Fourfold | 1.85263 and 3.25998 | 1.73709 and 1.92366 | 0.204823 and 0.360000 |
| Eightfold | 1.85271 and 3.25988 | 1.73708 and 1.92357 | 0.204835 and 0.360000 |

Each early center pair brackets the *entire* late field intervals of both preparations on the same grid. Continuity and the intermediate value theorem are sufficient, even if the field briefly changes direction. Any single-valued $G$ therefore takes each of its late values somewhere on that early center passage. In particular, if the interaction was held exactly off, so the parent continued on its original history, evaluating $G$ again on the same $\phi$ cannot by itself turn it on. This argument leaves open partial early response, a changed trajectory, dependence on other fields or momenta, and a switch with memory.

## A clock that changes during expansion

On the same plateau the parent neutral matter has positive constant oscillator action $J$ and mass $m$. Its rest-energy density $mJ/a^3$ drops by exactly a factor of eight during a radius doubling. The measured endpoints overshoot 120 slightly, giving ratios of 8.000001 to 8.000017 from radius 60. At the eightfold-grid center the corresponding densities are approximately $1.170\times10^{-8}$ and $1.462\times10^{-9}$. Unlike the scalar value, this density distinguishes those two late states once the neutral population exists. Whether a coupling to neutral matter can stay inactive at launch and deliver sufficient later work requires its own dynamical test.

Run `python timing/check.py --output timing/results.json` from the study directory. The replay reconstructs momenta from the raw holdout endpoints, compares them with the plateau records, reconstructs the rest densities from $mJ$, checks the scalar bound again in endpoint variables at 60-digit precision and verifies each early bracket and positive inter-grid gap. [Reproduction code](check.py) · [Full numerical results](results.json)
