# Reproducing the return calculations

[Overview](README.md) · [Prior thermal study](https://doi.org/10.5281/zenodo.25673522)

Use Python 3.12 with assertions enabled in this directory. These checks need only the standard library and the included files.

    sha256sum -c SHA256SUMS
    python3 -IB launch.py
    python3 -IB force/check.py
    python3 -IB force/cutoff.py
    python3 -IB selective/check.py
    python3 -IB selective/selector.py
    python3 -IB frozen/check.py --bounds

The proofs state their assumptions and identify the earlier shell and harmonic bounds used as inputs. Rational checks verify numerical inequalities under those inputs. The following optional cross-check rebuilds the initial pressure enclosure from the earlier study in a checkout with the linked directories present.

    python3 -IB selective/check.py ../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.py

## Independent numerical comparisons

Install NumPy for these calculations. They use floating point and test finite sets of ages, fields or settings.

    OPENBLAS_NUM_THREADS=1 python3 -IB force/sample.py
    python3 -IB frozen/check.py
    python3 -IB frozen/sample.py

* [Prepared coherent launch](force/README.md). The [independent code](force/sample.py) solves for the rotations by bisection, reconstructs both ports, and integrates over direction and the full flight window at six ages. The orders are 48, 96 and 192. At age 0.099998374 the total store divided by $J_0$ is about 0.000242343 and the remaining inventory allowance divided by $J_0$ is about 0.0000011284. The computed direct fraction is 0.0397692.
* [Frozen spectrum](frozen/README.md). Directly sum the stationary amplitudes over 512 and 1024 encounters and compare with the closed form. Vary the phase partition from 64 to 256 cells for the example at one direction. The separate analytical pressure bound covers all directions and resonance centers under its assumptions.
* [Short line](frozen/sample.md). Propagate six carriers from zero using exact steps for linearly interpolated envelopes. The code checks the two output ports, the loss term and the stored-energy rate. It refines the ramp from 2048 through 16384 steps and checks interpolated thermal normalizations against direct sums. The six carriers use about 88.7% to 90.4% of their respective conservative power allowances at age 0.10001. The [shared-carrier version](shared.md) changes the spectral weights.

Rebuild the [report](returns.pdf) with Matplotlib and NumPy using **python3 -IB brief/build.py**. The generator also checks the taper estimate using rational arithmetic and verifies the two combiner power fractions at 501 phases. PDF bytes can vary with rendering libraries and fonts.

## Literature and scope

* [Pilozzi, Danieli and Conti, 20 December 2026 preprint](https://arxiv.org/abs/2612.33589) study a passive beam splitter in a coherent loop with a finite propagation delay. The recursive and frequency-domain descriptions motivate checking both the field sum and the energy in the return path here.
* [Vodenkova and Pichler](https://arxiv.org/abs/2311.07302) treat quantum feedback with time delays using tensor networks. This illustrates the difference between a field with memory and a memoryless rate law. The calculations here use linear power amplitudes and specified correlations.
* [Patel and Michielssen](https://arxiv.org/abs/2003.06985) connect scattering delays to field energies in electromagnetic systems. The selector argument here uses two finite frequencies and an explicit quadratic energy balance. It does not assume a general identity between a group delay and positive stored energy in every geometry.
* [Wang](https://arxiv.org/abs/2407.17000) derives phase restrictions on couplings in time-reversal symmetric temporal coupled-mode models. The freely controlled rows here obey a power balance. Their physical reciprocity and implementation remain open.
* The [HDblast source calculation](../HDBLAST_CAUSAL_STEERING_20261226/source.md) supplies the normal force and thermal normalization. In the separate [black-hole surface project](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal), matching reflected power can leave a phase ambiguity. The shared-input comparison likewise keeps the phase information. No parameter values or detector conclusions are transferred.

These references motivate methods and limitations. They supply no observation of an HDblast shell.
