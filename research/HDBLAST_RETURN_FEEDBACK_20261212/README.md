# Does the shell still expand when the reflected wave changes the source?

**Both reference shells still turn outward. Two other pulses show why it matters to follow the wave back.** With the incident waveform held fixed, these two additional tests predicted expansion. Once returning energy changed the source's motion and the gravity between the source and the shell, the field fell short of its energy barrier on its first attempt.

The calculations begin with a closed universe represented by a shell in a five-dimensional space. The shell already exists and starts contracting from rest. The question is whether energy arriving from the surrounding space can stop that contraction. This is a model of a possible transition to expansion. It does not explain the origin of spacetime or establish a cause of the Big Bang.

![The original 12 turns occur earlier with feedback. Five other original cases fail in both calculations. Two further examples turn with the input fixed and fail the first climb with feedback.](feedback.png)

## What changed

The [previous study](../HDBLAST_RESONANT_CAPTURE_20261212/) kept energy missed by the field as radiation on the shell. A [follow-up](https://github.com/maldonado-research/HDblast/issues/157#issuecomment-7643570103) let that energy escape toward the source while prescribing the wave arriving at the shell. Here the two streams of radiation cross in a gap whose gravity responds to both.

There is one identical source on each side of the shell. Each carries two oscillations. We specify the energy they release on the source's own clock. The shell's field stores energy as it climbs a potential barrier. Its motion also sends power back toward the sources. Each source absorbs that return as additional energy in its own rest frame and recoils. This changes the clock rate and energy of the next incoming wave. We calculate these changes during the entire direct pulse.

The source still has an important restriction. Its oscillations follow the original emission law. Absorbed energy changes the source's mass and motion, without directly exciting the oscillations or generating a new pulse. The [physical assumptions and literature](literature.md) describe why that distinction matters.

## Which outcomes survived?

Before evaluating the further 15 mixtures with feedback, we [recorded the test](https://github.com/maldonado-research/HDblast/commit/e7b40a4c137c38184f6901a8e24729fbfbac5575) using the two already evaluated design cases. On the 17-point grid the two methods agreed on all 12 turns and all five failed first climbs. With feedback, all 12 turns occurred earlier relative to the end of the incoming pulse, by about 0.19% to 2.50%.

The following times are measured from the last direct ray, in model units. The three rows with turn times reflect three different treatments of the same two source preparations.

| Quantity | Center | Offset |
| --- | ---: | ---: |
| Turn time when all missed power stays on the shell | 3.63145 | 3.58337 |
| Turn time with return and fixed incident waveform | 3.65772 | 3.61897 |
| Turn time with return and feedback | 3.65068 | 3.59956 |
| Minimum shell radius with feedback, from 4.7 | 4.59918 | 4.60012 |
| Energy received per unit solid angle with feedback | 1.350345 | 1.349982 |
| Energy absorbed by **one** source by its emission cutoff | 0.001903 | 0.002804 |
| Incident energy already received by the earliest possible reply | 80.36% | 78.39% |

The leading edge has zero amplitude. Its travel time sets a limit on when a reply from a source can arrive. Gravity in the gap can change the incident signal even before that reply. The two energy rows use different local clocks and different surfaces. Simply subtracting one from the other would give an incorrect balance.

### Two cases the grid missed

We searched near both ends of the range of successful mixtures. Two additional examples, selected **after** that search, exposed an error one can make by holding the incident waveform fixed.

| Mixture coordinate | Fixed-input turn time | Change in incident energy with feedback | Result with feedback |
| ---: | ---: | ---: | --- |
| −1.134765625 | 3.17901 | −0.0283% | Field fell short |
| 1.8154296875 | 3.21881 | −0.1146% | Field fell short |

In both examples the scalar still had **more energy than the barrier height at the end of the pulse**. An independent calculation of the last-ray states and a [bound on the remaining friction](rays/edge.md) show why the field had to stop short. The [fixed-input energy bound](control.md) gives the opposite result for the same two mixtures. The timing of delivery changed along with the energy. The percentages are specific to these examples and cannot serve as general tolerances. A failed climb leaves any later attempts unresolved.

[All settings, search paths and results](scan/)

## A constraint on how much energy can be lost

Escaping radiation changes the gravity in the gap. A [combined energy and mass inequality](donor.md) still limits the total power sent back and the power converted to radiation on the shell. For the chosen launch and potential, suppose the field reaches its crest after the last incoming ray and no later than the first turn. Write $F$ for incident power per unit area, $L$ for returning power and $J$ for radiation production on the shell. The necessary condition is

$$
\frac{\int_{\rm front}^{\rm crest} a^3(L+J)\,d\tau}
     {\int_{\rm front}^{\rm tail} a^3 F\,d\tau} < 0.03276 .
$$

The two calculations give **1.227%** and **1.336%**. Meeting the bound does not guarantee expansion. A second [necessary condition](weakening.md) requires the interaction strength to weaken by **more than a factor of six** during illumination for either reference pulse to reach the crest by the first turn. This result allows escape and uses the crest requirement. The earlier constant-coupling exclusion used a different set of assumptions.

## What happens to the source?

After the last direct ray, the source is already moving inward. For the two reference histories, the [post-emission analysis](post/) bounds when it encounters a marginally trapped surface. This happens on an earlier incoming light-ray slice than the shell's turn. The shell remains outside the trapped region. The argument does not determine the global event horizon or what happens at the center.

By elapsed time 5,000 the modeled radiation fraction exceeds 99.997% in both reference histories. This fraction excludes shell tension and refers to a fluid with prescribed pressure. The model supplies no calculation of particle abundances, thermal equilibrium or an observed temperature.

## Checks and reproduction

* [Outgoing calculation](coupled/) follows rays across the moving gap. [A second calculation](rays/) uses integral equations along both families of light rays. They use the same physical assumptions and different numerical methods. [Clock tests](clocks.md) bound the transfer and check the first return separately.
* [Numerical verifier](verify.py) checks [11 earlier inputs](inputs.sha256), recomputes the five output tables, compares both calculations and checks energy, trajectory and classification constraints. [Budget](budget.py) and [coupling](weakening.py) checks use rational arithmetic for finite inequalities on the archived launch data. The time integrations remain numerical.
* From this directory, use a new or empty output directory. The reference stack uses Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. The [figure](figure.py) uses Matplotlib 3.10.8 and the saved scan table.

~~~sh
python -I -B verify.py --output-dir /tmp/hdblast-feedback
python -I -B figure.py --output /tmp/hdblast-feedback/feedback.png
~~~

The next test should let the absorbed energy excite or heat the source and allow delayed emission with a specified phase law. The model also needs a microscopic origin for the signed drive and the surface coupling, a test of disturbances that break spherical symmetry and observational predictions. The counts above describe selected simulations. They carry no observational significance level.

[Zenodo edition](https://doi.org/10.5281/zenodo.25112620) · [Previous edition](https://doi.org/10.5281/zenodo.25110959)
