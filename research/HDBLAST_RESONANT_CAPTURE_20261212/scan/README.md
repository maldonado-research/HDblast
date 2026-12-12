# Changing the incoming pulse and the wall response

The two design pulses had already been used in choosing the field response. To test it away from those cases we [published the grid and prediction](https://github.com/maldonado-research/HDblast/blob/aae3ccc30df901ee14d62112b49e8a9bb80d6cfd/research/HDBLAST_RESONANT_CAPTURE_20261212/scan/protocol.md) before evaluating the other mixtures. That commit contains the coupled solver. Later diagnostic additions are described [here](../live/). All trials use the original equations, parameters and event definitions except for the variations specified below. These are deterministic model runs.

## The source test

The initial displacement angle is $\theta_c+f(\theta_o-\theta_c)$ with fixed total donor energy. $f=0$ and $f=1$ are the center and offset preparations. Their angles are approximately 0.01452 and 0.09640 radians. The [protocol](protocol.md) assigned a definite expectation to **three** intermediate cases. All three passed.

| Tested $f$ values, step 0.25 | Role | Outcome | Number |
| --- | --- | --- | ---: |
| −1.50, −1.25 | Extrapolation | Field reversed below crest | 2 |
| −1.00 through −0.25 | Extrapolation | Shell turned outward | 4 |
| 0 | Design | Shell turned outward | 1 |
| 0.25, 0.50, 0.75 | Interpolation | Shell turned outward | 3 |
| 1 | Design | Shell turned outward | 1 |
| 1.25 through 1.75 | Extrapolation | Shell turned outward | 3 |
| 2.00 through 2.50 | Extrapolation | Field reversed below crest | 3 |

The three predicted cases turned at 3.6596, 3.6614 and 3.6361 after the last direct ray. All 12 turns on this grid had positive expansion rates at time 25. The five other cases stopped on the first ascent. Their later evolution is unclassified. This grid makes no claim about untested values between points or the distribution of physical sources. It varies the outgoing oscillator mixture without rerunning the formation of the donor.

## Separate sensitivity tests

These choices were exploratory. Each row varies just one parameter relative to $(B,L,h,\eta)=(95,69,0.1,0)$. A turn requires that the field also pass the crest and shoulder. Entries marked “fell back” are field reversals below the crest.

| Changed parameter | Center | Offset |
| --- | --- | --- |
| Gain $B=85$ | Fell back | Fell back |
| $B=90,100$ | Turned | Turned |
| $B=105$ | Fell back | Turned |
| Scale $L=60$ | Turned | Fell back |
| $L=80$ | Fell back | Turned |
| Core $h=1,3$ | Turned | Turned |
| $h=5$ | Fell back | Fell back |
| Power bypassing the field $\eta=0.5\%,0.9\%$ | Turned | Turned |
| $\eta=0.95\%,1.0\%$ | Turned | Fell back |
| $\eta=1.2\%$ | Fell back | Fell back |

That gives 17 turns and 11 first-ascent failures in 28 controls. The bypass fraction sends power to radiation on the shell. Actual escape back into the bulk would alter the gravitational equations. More coupling need not improve the outcome because it also increases damping.

## Checks

The [runner](check.py) evaluated all 45 cases at two resolutions. Their event classifications agree. The largest scaled change in the selected event quantities was below $2.6\times10^{-9}$. No changes of direction during illumination were found on the sampled grids. We also [bounded the first climb from the last-ray data](../ascent.md) without following the post-pulse trajectory numerically. These checks share the launch and matter assumptions.

In [results.json](results.json), event_time is the time of the shell turn for a success and the time of field reversal for a failed first climb. The reference is the last ray. Comparing times for these two different events as if they were one observable would be misleading. The displayed fractions of prompt radiation use integrated incident energy as the denominator.
