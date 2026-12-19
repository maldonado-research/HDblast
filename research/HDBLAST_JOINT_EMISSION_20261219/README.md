# Which radiation can carry the pulse?

**Ricardo Maldonado · HDblast · 19 December 2026**

[Four-page force test](force.pdf) · [Five-page timing study](joint.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#joint) · [Reproduce and check sources](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25404906)

Could a higher-dimensional pulse deliver a delayed burst to an expanding wall? A [radial calculation](../HDBLAST_SOURCE_PRESSURE_20261219/README.md) allowed a source to hold back energy early and increase the later mean arriving flux by 5.68%. This study asks what it would take for a thermal emitter to do that. The percentage is a **model benchmark**, with no identification with a measured cosmological signal.

**The strongest result is a conditional exclusion.** Even a source with many thermal channels can push too hard on its own surface. For the stated energy, time and storage targets, allow a 1% average shortfall in normal momentum relative to an outward radial beam. With the stationary gravitational junction enforced and no other stress outside the surface, a [checked inequality](junction.md) excludes the entire range
$$
 \epsilon X^2\le16{,}000,\qquad \epsilon=N G_5 T_*^3,\qquad X=R T_* .
$$
Here $N$ counts independent massless scalar fields, $G_5$ is the five-dimensional Newton constant, $T_*$ is the source temperature at first return and $R$ is the anti-de Sitter radius in natural units. For illustration, at $\epsilon=0.01$ the product $RT_*$ would need to exceed about 1,265. Larger values remain unproven.

## Why the tests differ

| Conditions in the local four-space continuum | Required scale $\epsilon X^2$ | What determines it |
|---|---:|---|
| Entire preparation with power bounded by the starting thermal capacity | At least about 4,237 | [Integrated entropy and momentum](aggregate.md) |
| Include cooling while leaving the force required by gravity free | About 8,023 at the relaxed optimum | [Time bound and numerical schedule](cooling.md) |
| Also impose the stationary source junction | Strictly above 16,000 | [512 checked inequalities](junction.md) |

The relaxed schedule finishes with about **4.6 times** the normal force the emitter can support at that state. Excluding this one schedule would leave other possibilities. The last test rules out **every** allowed history in the stated range by showing that the source needs more time than it has. The [proof checker](certificate.py) treats the design targets as exact decimal inputs. They are motivated by a radial model. Oblique propagation to the receiver could change the required targets.

## Two ways to test a candidate emitter

1. **Start with its radiation modes.** An independent thermal scalar has one radial monopole per species. Under weak collective gravity and short thermal wavelengths, the [mode count](radial.md) falls short even at the start. More directions carry more power but decrease normal momentum per energy. Compare [two integrations of the discrete modes](angular_check.md), [the best continuum filter](cone.md) and the [independent Einstein tensor calculation](junction_check.md).
2. **Start with a desired radial history.** Grant the emitter independently adjustable one-way channels and a reversible internal store. [Local entropy accounting](modes.md) limits the benefit of attenuating the whole spectrum. At 10% transmission the outgoing entropy ratio is about 5.50 while the local allowance is only 1.032. Passing the lowest frequencies completely is more effective. The [comparison proof](comparison.md) reduces the simultaneous pressure and entropy constraints to choosing one turn. The optimal source never switches off completely.

With an absolute pressure rate limit of two in model units, the [ideal spectral selector](aperture.md) needs about **31.35 times** the starting power available before filtering to match the 5.68% later gain. At closing the radiation density is still about **12.45% below** uninterrupted emission. The extra capacity supplies a choice of frequencies. The emitter starts with the same mass. See the [full search](search.md), [35 cases](cases.csv), [fixed entropy matches](independent.md) and [large-rate behavior](asymptotic.md). These radial histories presume independent channels and cannot be installed unchanged in an oblique geometry.

## What remains open

The next calculation is a self-gravitating distribution of outgoing rays with angular momentum. Propagate it to a moving receiver, track missed and returning rays, and enforce both junctions before refitting the energy and storage requirements. A coherent initial field, incoming radiation, additional matter stresses or other microscopic conversion mechanisms would need different tests.

This AI-assisted study concerns a specified classical geometry and illustrative material laws. It establishes neither a viable thermal source nor plasma formation, a higher-dimensional origin of the Big Bang or evidence for such an event. The analytical exclusions, floating-point solutions and physical hypotheses have different scopes.
