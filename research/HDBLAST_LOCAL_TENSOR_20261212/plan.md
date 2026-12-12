# A later time to test on a new grid of source sizes

12 December 2026. Follow-up to [the echo band](../HDBLAST_TENSOR_BAND_20261212/). This is a numerical prediction about the same model.

## What we have already seen

For a whole smooth cap the old time can fail. We saw that at radius 0.00146 on both channel laws. A search using the constant-length channel, 2048 steps, stride 512 through n = 49152, and radii 0.00100, 0.00102, …, 0.00146 suggested a later interval where the signs swap. We looked at the logarithmic growth of the distortion norm, a rate norm and a normalized correlation between distortion and rate from receiver time 0.0085 to 0.0179. We chose the new time using those results.

## Prediction before checking the new radii or stretching law at this time

For the same [smooth TT bump](smooth.md), use the 23 intermediate radii 0.00101, 0.00103, …, 0.00145. Use both reflection signs and both length laws from the [original tensor study](../HDBLAST_TENSOR_ECHO_20261212/). Retain the prescribed common time profile, no angular filter, and no other change of launch or coupling. Normalize the spatial pattern to unit integrated norm.

From 0.016137 to 0.016463 in receiver time, inclusive (0.01630 ±1%), predict a **growing** whole-sphere distortion norm for the fixed end and a **falling** norm for the free end. Test the sign of its half squared-norm derivative, the sum of squared source coefficients times amplitude times proper-time derivative. Use the radial solver at 2048 and 4096 steps and sum through n = 98304 with n = ell + 1. Use strides no larger than 512 and compare disjoint orders. Check every intersecting segment of the cubic time interpolant, not just the middle. Report any failures, inconclusive bounds or stride disagreements.

Also repeat on the 24 pilot radii. As a separate stress test, change the exponent of the smooth bump by factors of 0.75 and 1.25 at radii 0.00100, 0.00123 and 0.00146. Report where the rule breaks. These variations are outside the prediction. No observational data, external replication or statistical significance is implied by this split between neighboring deterministic cases.
