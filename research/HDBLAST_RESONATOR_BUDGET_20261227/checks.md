# Reproducing the resonator study

[Study](README.md) · [Illustrated report](resonators.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#resonators)

Keep the research directories together. The exact checks import the [earlier pressure enclosure](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.py), which uses only the standard library. From this directory use Python 3.12 with assertions enabled.

    sha256sum -c SHA256SUMS
    python3 -IB resonator.py
    python3 -IB split/split.py
    python3 -IB switch/switch.py
    python3 -IB switch/cutoff.py
    python3 -IB paths/paths.py
    python3 -IB coherent/control.py
    python3 -IB coherent/thermal.py

The first script bounds the junction, thermal cone, passive inventory, active drive and mode count. The next three check the splitter and two different ranges of carriers. The fifth checks delay errors with rational arithmetic, then runs a floating-point wave test at three smaller sizes. The sixth check tests the coherent envelope construction with two lifetimes. The final one compares the required field correlation with the bound for delayed thermal replicas. The checks verify numerical inequalities used in the written derivations. They cannot verify a proposed material law.

For [independent calculations](numerical/check.md) run the first command below with NumPy and SciPy. The second rebuilds the illustrated PDF using Matplotlib. Font installations may change its bytes.

    python3 -IB numerical/check.py
    python3 -IB brief/build.py

For the web controls the shorter lifetime is an integer from 100 through 160 in millionths. The displayed minimum inventory uses $1.8726\tau$ rounded down. The peak drive test takes the largest lower bound from $a=1.84,2.3,3.2,7.6$ in the [weighted energy inequality](resonator.md). Nonpositive values leave the test open. The displayed positive percentages round down to tenths.

## Primary sources and scope

* [Beutel, Zhou and Fan, arXiv:2611.25181](https://arxiv.org/abs/2611.25181) study constraints on background scattering and resonant channel couplings in temporal coupled-mode theory. The inlet considered here has a fully reflecting background. We impose the leakage inequality explicitly.
* [Zhang, Hsu and Miller, arXiv:1810.02727](https://arxiv.org/abs/1810.02727) and [D. A. B. Miller, arXiv:2608.12578](https://arxiv.org/abs/2608.12578) give wave brightness limits for passive systems. Here we use a contraction from an incident history to stored amplitudes at a fixed age. The thermal covariance envelope is an additional assumption.
* [Virally et al., arXiv:2510.01128](https://arxiv.org/abs/2510.01128) study bounds on indexed channel amplitudes for structured linear media. A geometry-specific mode bound would help test whether the required state count is attainable.
* [Globosits, Hüpfl and Rotter, arXiv:2403.19311](https://arxiv.org/abs/2403.19311) analyze wave action and pseudounitary Floquet scattering in time-periodic photonic media. Our oscillator switch uses a number-conserving Hamiltonian. It does not model the general frequency-converting medium.
* [Bundgaard-Nielsen et al., arXiv:2612.22697](https://arxiv.org/abs/2612.22697) treat quantum pulses and delayed optical feedback with a phonon bath. Retaining correlations across time bins is relevant to a future preparation and reset test. Their system and scale differ from this cosmological model.
* An earlier [surface response example](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal) in a different research project shows why total power can miss angular differences. Here the junction uses both power and normal momentum. No parameters or detector measurements transfer from that example.

The calculations apply the cited methods and standard energy inequalities to a stipulated shell. The references supply context for the modeling choices. They offer no observational confirmation of HDblast.
