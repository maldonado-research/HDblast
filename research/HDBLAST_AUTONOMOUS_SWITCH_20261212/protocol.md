# Four predictions for a switch with limited energy

A previous [check of the prescribed taper](https://github.com/maldonado-research/HDblast/pull/229#issuecomment-7645269286) tested four mixtures near the lower edge. Their old signs and outcomes are known. We have tested the dynamical switch on the original lower mixture, both design launches and the upper edge at the larger budget, and explored reduced budgets at the original lower mixture. We have not evaluated the four mixtures below with the new law before this commitment.

Fix the [new solver](switch.py), common initial total proper energy, internal kinetic energy 0.001 per donor per unit solid angle, a position taper over the final third of the nominal travel and a cut at 1.25 times the previous emission duration. Start the controller at unit speed.

For each of −1.10, −1.12, −1.15 and −1.17 the predictions are

1. With the velocity interaction (negative sign), the switch closes by the cut and the shell subsequently turns before 25 time units after the final signal.
2. With the dual interaction (positive sign), the switch runs back through its starting edge with negative speed by the cut, leaving the channel open. No unilluminated evolution is applicable in that case.

Report each sign separately, including any exception. Count a partial reversal that remains in the transition region as unresolved for the second prediction, even if its speed was briefly negative. Compare the outcomes on 2,048, 4,096 and 8,192 steps. This tests extrapolation between nearby model settings. It has no observational significance level.
