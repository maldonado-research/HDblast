# Does a burst of soft particles survive a change in the emission law?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/feedback/) · [Numerical study](model.md) · [Zenodo](https://zenodo.org/records/25238973) · [License](LICENSE)

HDblast asks whether energy from a proposed higher-dimensional event could produce the hot initial state of our universe. Here we start after a parent population has been supplied. Its daughters enter an initially empty visible sector. A boson already present in a low-momentum state can make another emission into that state more likely. Can this effect produce a thermal plasma?

**The predicted burst depends strongly on how quickly a new particle can influence the next emission.** In the immediate model, updating occupations during emission raises the number of particles entering their first collision by a factor of about 98 and their energy by about 10.5 in one numerical example. Even then only 0.23% of the available energy has reached a first collision. Two changes to the response law give much smaller effects of particle statistics. The calculation leaves open which law, if any, describes the physical process.

**Even the burst leaves too few particles.** Through the first 0.001 e-fold of expansion, at the same processed energy a specified ideal thermal gas needs more than twice the available processed count. This holds with or without a constraint on net energy injection, for the immediate and occupation tests. It assumes no additional particle production in the processed pool. Different particle content, interactions or chemical potentials require a new comparison.

## What has been established

1. [Where the sensitivity comes from](scales.md). More than 98.1% of the net excess in the [earlier single evaluation](../HDBLAST_KINETICS_20261215/statistics.md) comes from a band that has accumulated less than 0.059 radians of free phase. There the classical first-encounter rate exceeds eight times the soft particle energy in natural units. This raises a question about treating these modes as resolved particles.
2. [Immediate feedback](optical.md). At $t=\log a=0.001$ the ratio of processed counts to the classical calculation exceeds 36 and the energy ratio exceeds 2.5 for every fixed parent occupation from 0.01 to 1 at fixed bare supply. These are analytic lower bounds. The 98-fold numerical example uses 0.01.
3. [Changing the response](response.md). A finite-duration angular integral motivates two sensitivity tests. Limiting only the scalar occupation changes processed counts by less than 1.8% and processed energy by less than 1% relative to the original classical source. Weighting the entire matched transition instead gives changes below 0.62% and 0.41% relative to its **own weighted classical control**. These are upper bounds on the effect of statistics for the specified equations. The second control changes the absolute production rate at fixed bare supply.
4. [From collision time to a count bound](count.md). Even if the earliest allowed collisions occur as fast as possible, the processed energy has a lower bound proportional to the processed count to the power $4/3$. For immediate or attenuated occupation feedback the massless thermal target requires over 2.26 times the processed count at fixed bare supply and over 2.01 times the count at fixed net energy. At least 33.2% and 27.8% of the processed energy, respectively, would need reassignment between momentum ranges to match that spectrum.

The [model and methods](model.md) give absolute numbers, both controls, grid checks, the role of the inverse process and the limits of extrapolation. The [interactive page](https://maldonado-research.github.io/HDblast/feedback/) compares the immediate and occupation tests. No result here determines the reheating temperature or supplies observational evidence for a higher-dimensional origin.

## What changes when the partner momentum can vary?

The two sensitivity tests above keep the original momentum band. In a [separate finite-time benchmark](window.md), both daughter momenta vary. A spatially uniform pulse supplies work and preserves momentum. In one spin channel with real switching, the mean inverse sum per pair is less than 48.8% of the energy-conserving value for the chosen duration. The free daughters carry more than 3.18% extra energy per pair. A closed model must explain that cost.

Even as the first inverse moment falls, the pulse opens arbitrarily low momenta. Inserting the resulting unscattered population into the next statistical factor produces a logarithmic divergence under the conditions in the benchmark. Prior scattering can remove it. With the same spectrum in each emission batch the test is whether the mean of $\log_+(1/z)$ is finite, where $z$ is the accumulated scattering depth. This concerns a single insertion in a frozen background. It leaves the time-dependent kinetic problem open.

[Evolving the parent spinor during expansion](spin.md) gives the same rounded upper bound of 48.8% for the inverse sum per pair in one specified helicity channel. The parent frequency changes by less than 0.000000201 while the mean free daughter energy exceeds 0.5159, compared with an initial 0.5. This calculation retains external switching. It leaves the energy budget and absolute rate in an autonomous system open.

## How this relates to prior work

Stimulated emission into low-momentum states has precedents in [Kaiser, Malaney and Starkman](https://arxiv.org/abs/hep-ph/9302261) and [Yin](https://arxiv.org/abs/2301.08735). [Sakurai and Yin](https://arxiv.org/abs/2410.18968v1) consider rapid production from scattering. Their sources and bath assumptions differ from this initially empty example. [Moroi and Yin](https://arxiv.org/abs/2011.12285) compare Boltzmann and field-theory descriptions for a scalar condensate. [Rai and Boyanovsky](https://arxiv.org/abs/2012.10727) study finite horizons in a radiation-dominated cosmology. [Kamada and Sakurai](https://arxiv.org/abs/2609.08420v1) investigate how decay rates emerge over finite times. These studies motivate checks of the approximations here. None supplies the response law used in this comparison.

**Next priority.** Derive a finite-time production kernel for a specified parent state and interaction. Keep the partner momentum distribution, off-shell support, reverse reactions and the energy stored in correlations together. Check the long-time limit against the local rate and test whether the very soft band survives with a consistent scattering width. Fitting a free suppression factor to the 98-fold example would leave this question unanswered.

## Reproduce the study

Use the repository root or the extracted cumulative archive, with the study and site at their original relative paths. The tested environment uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler named g++. See [the pinned workflow](../../.github/workflows/feedback.yml).

```sh
cd research/HDBLAST_FEEDBACK_20261215
sha256sum -c SHA256SUMS
python3 -I -B replay.py
```

The replay checks the arithmetic in four arguments, compiles the comoving solver in a temporary directory, compares two independent methods, and checks all 800 ratios in the [CSV](feedback.csv) against the calculation and the embedded page data. Each of [optical.py](optical.py), [scales.py](scales.py), [response.py](response.py) and [count.py](count.py) uses only the standard library. The [pulse calculation](window.py), [independent time and daughter integration](window_verify.py) and [Dirac mode check](spin.py) use NumPy and SciPy. The optional PDF covers the expanding models. Rebuild it with **python3 -I -B brief.py** using ReportLab 4.4.9 and DejaVu fonts. The study combines idealized equations, analytic bounds and numerical estimates. The plots contain no observational data.

This is AI-assisted theoretical research. Independent reproduction and critical review are welcome.
