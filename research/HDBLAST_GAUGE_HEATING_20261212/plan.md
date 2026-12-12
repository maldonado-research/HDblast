# Test plan for thermal gauge friction on the contracting shell

This is a model study following [the finite response calculation](../HDBLAST_HEAT_RESPONSE_20261212/README.md). It asks whether an already hot pure gauge bath can support both a turn and sufficient expansion under the same assumed heating law. Examine separately whether the law could start from zero and whether an ordinary compact field could realize its parameters.

## What informed the design

Exploratory runs of the zero receiver heat launch used 2048 to 16384 steps. Post-cut pilots on the 8192 inputs included kinetic fractions 0.0001 and 0.01, zero to very large thermal strength, and selected direct Radau comparisons. They suggested loss of a turn at low strength, different outcomes near 500 for the two mixtures, an entropy threshold between 600 and 700 and reversal for the larger seed around 100000. The grid below is informed by this exploration. Nothing here is a blind observation or a significance test.

## Comparison

* Keep both endpoint sources, negative sign, energy 0.01 and the 1.25 cut convention of the preceding study. Set the response coupling to zero during transport. At the cut debit a fraction delta of the wall kinetic energy to radiation, keeping the total energy fixed. This prescribed conversion represents an unknown fast process. Project the small numerical junction error onto gap mass at fixed H and check sensitivity by moving H instead.
* For each endpoint, test delta in {0.000001, 0.0001, 0.01} and K in {0, 100, 450, 500, 550, 600, 625, 650, 675, 700, 1000, 3000, 10000}. Add delta 0.01 with K=100000 and an unseeded cold control for each endpoint. Use gamma = K r^(3/4) in both scalar loss and bath gain. Primary cut resolution 16384, compare with 8192. Compare turn, lock or first failed climb with direct radiation, mass and radius evolution on selected cases. Keep failed trajectories.
* Stop at a reversal before the crest, the contracting radius lock, recollapse or elapsed receiver time 5000. Identify a turn by a positive crossing of H. Check continuing expansion, radiation share of wall matter at least 99%, and Q=a r^(1/4) at the endpoint against the preceding 50 micrometer example, assuming complete conversion into visible radiation with 106.75 degrees of freedom there. Track residual bulk contribution. This conversion is an additional assumption.
* Use g=16 for the source plasma, kappa=0.00001, bias ceiling 0.1, and check T/f. Examine the linear vacuum approximation on the pulse separately. Keep the small-bias and field-range tests distinct from the mathematical evolution. No inference of actual thermalization, observational fit or unique parameter interval follows from the grid.
