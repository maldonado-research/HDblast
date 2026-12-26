# Reproduction and scope

[Overview](README.md) · [Clock and transport](transport.md) · [Independent grid](grid.md) · [Brief source](brief/steering.tex)

The numerical and analytic checks require Python 3.12 with assertions, its standard library and g++ with C++17 support. Run in this directory.

    sha256sum -c SHA256SUMS
    python3 -IB source.py
    python3 -IB actuator.py
    python3 -IB phase.py
    python3 -IB verify.py --compare
    python3 -IB verify.py
    python3 -IB grid.py

To reproduce all stored cases and vary numerical resolution, also run

    python3 -IB verify.py --full
    python3 -IB verify.py --refine
    python3 -IB grid.py --refine

To rebuild and check the illustrated report, install XeLaTeX with the packages in [steering.tex](brief/steering.tex) and [the PDF inspection dependency](brief/requirements.txt), then run **python3 -IB brief/build.py** and **python3 -IB brief/verify.py**. Output bytes may depend on TeX and font versions.

## Evidence and controls

* [source.py](source.py) checks rational enclosures for the analytic inequalities. [actuator.py](actuator.py) checks the reserve and heat bounds, integrates the analytic steering trajectory and compares input work to dissipated plus stored energy. [phase.py](phase.py) checks moments and autocorrelations exactly for a family of finite causal kernels and separately integrates the paired mechanical work with RK4.
* [verify.py](verify.py) checks 46 stored source-label cases. The default replays eight at (600, 12, 64). The full replay uses (1000, 16, 96). Refinement tests those eight cases at (1000, 24, 96) and (1400, 16, 144). The maximum fractional changes over seven observables were below $7.0\times10^{-10}$ and $6.4\times10^{-8}$ respectively. Shortening the source grid alone from 0.80 to 0.75 left those entries unchanged at the reported precision. All sampled closing labels in the main table are below 0.688. The code checks sampled incidence, clock monotonicity, integrated flux, heat and mass residuals.
* [grid.py](grid.py) validates [64 rows](grid.csv) using two meshes of 29 cases and one of six. It reruns the coarse grid by default. The comparison option in verify.py reads the stored tables and independently forms ratios to the matched unsteered cases. At 1,800 retarded times the maximum raw fractional discrepancy between solvers was $1.37\times10^{-7}$ or less. The maximum absolute difference between their dimensionless contrasts was below $1.61\times10^{-7}$. These tests cover early flux, late flux, density, cumulative input, expansion work, stored energy and inverse radius. The six shared fine-grid contrasts differed by less than $1.7\times10^{-9}$ from the source-label solver.
* These are discretization comparisons. They do not give rigorous error intervals for the field evolution. Both codes assume geometric optics and identical constitutive laws. Examples were explored across delays and tap spacings, including a search for opposite signs. No statistical detection is inferred.

## Context for the physical assumptions

The [preceding study](https://doi.org/10.5281/zenodo.25655335) supplies the coupled Einstein–Vlasov model, initial data, thermal channels and local harmonic counting bounds. A [related rotating-surface calculation](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal) motivated a comparison of complete causal histories at matched spectral power. Its geometry and observational data do not enter this calculation. The Fourier reversal and finite-difference identities used here are elementary.

Primary studies of electromagnetic emission illustrate effects that an instantaneous frequency selector can miss.

* [Messina and Ben-Abdallah, arXiv:2510.19378v4](https://arxiv.org/html/2510.19378v4), [journal version](https://doi.org/10.1103/sr25-xxbs). Their modulated dipole example near equation 56 shows how the drive supplies energy to frequency sidebands. A delayed control coordinate here does not include that exchange.
* [Sustaeta-Osuna et al., arXiv:2607.22340v1](https://arxiv.org/html/2607.22340v1), July 2026 preprint. Their dispersive and dissipative treatment compares thermal emission under different modulation laws. This motivates varying both the bandwidth and dissipation of a proposed selector before treating it as physical.
* [Vázquez-Lozano and Liberal, Incandescent temporal metamaterials](https://doi.org/10.1038/s41467-023-40281-2), [preprint](https://arxiv.org/html/2210.05565v1). Time modulation can affect correlations across frequencies. The independent stationary thermal inputs used in the present calculation need a separate dynamical justification.

These electromagnetic examples concern other physical systems. They supply neither a measured response time nor a material law for five-dimensional scalar radiation.
