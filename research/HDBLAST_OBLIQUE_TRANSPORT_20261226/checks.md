# Reproduction and related work

[Study](README.md) · [Data](cases.csv) · [Previous release](https://doi.org/10.5281/zenodo.25432694)

Use the study directory as the working directory, with Python 3.12 and assertions enabled. The first three scripts use the standard library. The third also compiles the [C++17 enclosure](bounds.cpp) with g++. See [arithmetic assumptions](bounds.md).

    sha256sum -c SHA256SUMS
    python3 -IB width.py
    python3 -IB variation.py
    python3 -IB verify.py
    python3 -IB transport.py > recomputed.csv

The data have 15 rows. The three source laws and the two clocks are defined in [the equations](solution.md). The last row in each group is a numerical fit, with the first row its radial control. The columns report law, maximum cosine deficit, first-light delay, source times at the window edges, mean relative to radial on the common and first-light clocks, closing density and comoving radiation relative to radial, window heat and work per unit solid angle, and the gravitational mass parameter per face at both edges. Only the second mean uses the first-light reset.

The production table uses fourth-order Runge–Kutta in source time with maximum step 1/2048, an additional receiver-time limiter and 16-point Gauss–Legendre quadrature. Steps split at the steering joins and use bisection for the exposure edges. [verify.py](verify.py) re-solves the fit and compares all stored columns. The maximum absolute deviations here were below 2.1 × 10⁻⁸ for 1/512 with 16 nodes and 7 × 10⁻¹⁴ for 1/2048 with 24 nodes. The [interval proof](bounds.md) uses a separate second-order scheme and analytical radial integrals. It concerns the pulse and radial control only. For the web curves, sample instantaneous flux at 2.25 + i/640 for i from 0 through 1600, then plot 100 times the fractional change from radial. Use peak deficits 0.001, 0.00278787984464, 0.005 and 0.01.

## Independent checks

The following commands use NumPy, SciPy and SymPy. The tested environment had Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 and g++ 14.2. The first two checks integrate the polar formulation with different variables and independent quadratures. The third computes the curvature and observer projections symbolically.

    python3 -IB polar.py
    python3 -IB steer.py
    python3 -IB geometry.py

To rebuild and check the five-page brief, use XeLaTeX with Latin Modern fonts, the packages in [oblique.tex](brief/oblique.tex) and [PyMuPDF](brief/requirements.txt). The build writes to the brief directory. Numerical checks include all 804 plotted points and the two tables. Different TeX and font versions can change the resulting PDF bytes.

    python3 -IB brief/build.py
    python3 -IB brief/verify.py

## Primary sources and scope

The project starts from the [specified launch](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md), the [radial target](../HDBLAST_SOURCE_PRESSURE_20261219/match.md) and the [source junction](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md). The following literature informed the formulation and the limits of the comparison. None supplies an observational detection of this mechanism.

* [Jhingan and Magli](https://arxiv.org/abs/gr-qc/9902041) and [Gair](https://arxiv.org/abs/gr-qc/0110017) studied dynamical spherical matter with angular momentum and tangential pressure. The use of a shell label and angular momentum varying between shells has precedent. Here the particles are massless in five dimensions, with emission and absorption boundaries.
* [Ostrowski, revised October 2026](https://arxiv.org/abs/2511.15540v2) treats inverse reconstruction with tangential pressure from prescribed data. The question here is how much information is lost by retaining only a single exposure. Its reconstruction hypotheses differ from the present boundary problem.
* [Asami, Yoo, Kitaku and Uemichi](https://arxiv.org/abs/2210.17112) investigate stationary rotating Einstein–Vlasov solutions in five-dimensional anti-de Sitter space. The present distribution has cancelling sideways currents and evolves in time.
* [Moschidis](https://arxiv.org/abs/1812.04268) addresses massless Vlasov matter in anti-de Sitter space with reflection. The current absorbing problem checks regularity only over the modeled passage. [Shen, Song and Wan](https://arxiv.org/abs/2611.15318) study weak null singularities for characteristic data. Loss of a single-stream label here would require further analysis before any spacetime singularity could be inferred.

The wider Maldonado research portfolio was used for methodological comparisons. In particular [scalar response](https://doi.org/10.5281/zenodo.25401842) and [horizon response](https://github.com/maldonado-research/black-holes-hrf) motivate checking which observables separate alternatives. No parameter or observational constraint from them enters this calculation. These references provide context without establishing priority for the mathematical results.
