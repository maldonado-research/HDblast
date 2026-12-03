# Local search near the original launch

The five initial states in the first experiment were chosen using source emission alone. After their first-barrier outcomes became known, we registered a local angle search between the crossing baseline at zero and each of the two turning launches at angles $\pm\arctan k$. Keep both stored energies combined fixed, set the initial momenta to zero, and vary the direction as $(\cos\theta,\sin\theta)$. The accepted step advancing past $\phi=0.012$ on the first ascent is classified as a crossing. A first change of scalar velocity from positive to nonpositive after entering $\phi=0.004$ and below $0.012$ is classified as a turn. Retain the validity guards of the coupled solver. An unresolved or invalid trajectory cannot classify an angle.

Bisect the opposite outcomes at twofold and fourfold radial resolution until each signed bracket width is below 0.003 radians. Test the actual fourfold endpoints again at eightfold resolution and if necessary expand the bracket toward the known broad interval and refine. This procedure finds adjacent sampled angles with different first-ascent outcomes. Additional transitions between sampled angles remain possible.

The subsequent long integrations use two launches selected halfway between zero and each fourfold bracket midpoint. Include the midpoint of the two bracket midpoints when it differs from zero and from both half-angles by more than 0.003 radians. The long-run outcomes were unavailable when these selection rules were fixed. The geometric and matter diagnostics in the long integrations determine what happens after the first barrier. [Coupled launch equations](../runs/)

After seeing separated fourfold boundary brackets, we selected an additional equal-split test confined to the first ascent. Take the average of the two absolute bracket midpoints and launch at both signs of this common angle, on the fourfold and eightfold grids. The initial mode energies then agree individually. The prospective first-ascent predictions are a crossing on the positive side and a turn on the negative side. This tests the proposed sign dependence directly at two new angles. It avoids assuming that the bisection classified the intervals between its samples.

## Outcomes

Both signs of the independently chosen equal-split test used **3.14514% of the initial source energy in the faster oscillator**. This corresponds to directions separated from the original launch by about 10.22°. Changing only the sign of that oscillator's initial displacement switched the first ascent from a turn to a crossing, on both the fourfold and eightfold grids. At eightfold resolution the negative case turned at a field value of **0.0107520**. The positive case crossed the top at **0.012** with scalar speed **0.0322915**.

| Side of original launch | Angle that crossed | Adjacent angle that turned | Fast-mode energy at those endpoints |
|---|---:|---:|---:|
| Negative | −0.16296046 | −0.16457393 | 2.632% and 2.684% |
| Positive | +0.19200292 | +0.19361639 | 3.641% and 3.702% |

Angles are radians. The twofold and fourfold bisections returned the same endpoint pairs out of 19 evaluated launches on each grid. The eightfold calculation then tested those four endpoints and reproduced each classification. Each bracket spans about 0.09245°. This reports how finely two different outcomes were separated in this scan. Continuum discretization errors and the physical uncertainty in the assumed source are separate questions.

The fourfold selection rule gave directions −0.08188360, +0.09640483 and +0.01452123 radians for the longer simulations. The signed split test ended at the first barrier. [Early trajectories and selected angles](results.json) · [Long integrations](../runs/holdout.py)

To reproduce this scan, run `python -I -B search.py --jobs 2 --output /tmp/hdblast-angle-scan.json`.
