# Test recorded after the 1024 pilot

12 December 2026 · Based on [the donor pressure comparison](../HDBLAST_DONOR_PRESSURE_20261212/) at [482b83a](https://github.com/maldonado-research/HDblast/tree/482b83ac98013f5865ca781d42199a1226a86ff6).

The reference run used the constant-length internal channel with the two echo signs. For a unit linear response to an imposed transverse traceless stress proportional to the channel’s energy density, the pilot at angular order 1024 gave a receiver amplitude maximum near receiver time 0.013335 for a fixed end and 0.014147 for a free end. Orders 2 and 256 were also inspected. The backgrounds were already known for both material laws. This is a test on nearby model inputs, with no astronomical data.

## Prediction for four additional comparisons

* Keep the same negative mixture −1.134765625, switch energy 0.002, feedback sign +1, internal length parameter 0.0015 and horizon twice the nominal switch time. Start the tensor perturbation at zero, use a mirror copy on the other side and no receiver tensor stress. Apply a single unit-norm tensor harmonic on the unit three-sphere to each donor with positive infinitesimal coefficient times its channel energy per unit solid angle divided by its radius cubed. Use the same tensor basis on both sides.
* Test angular orders **1000 and 1048** for both **constant length and length proportional to source radius**. Receiver time runs from the arrival of the first outward light ray. Use the signed derivative of the receiver metric amplitude with respect to receiver proper time in this basis.
* Primary prediction in each comparison at **0.01375** is **negative with the fixed end, positive with the free end**. Secondary prediction is that the maximum of the amplitude on [0.012, 0.016] occurs at least **0.0004 earlier** with the fixed end. Evaluate the interpolated maximum on the closed interval, including the endpoints. Use the earliest in case of ties.
* Report both tests separately for all four cases at 2048 and 4096 steps and retain any failures. Class a test as unresolved if the two resolutions disagree about passing. The original 1024 case is excluded from the score. Neither test is a statistical significance calculation.

The time and harmonics were chosen using the pilot. Resolving the angular order, initial orientation, emission time, material law and later evolution in nature are separate problems.
