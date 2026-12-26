# Reproduction, controls and context

[Overview](README.md) · [Transport](method.md) · [Shared metric](flow.md) · [PDF source](brief/bands.tex)

Run from this directory with Python 3.12, SymPy and a C++17 compiler named g++. The numerical programs use temporary build directories. Leave Python assertions enabled.

    sha256sum -c SHA256SUMS
    for job in ports launch modes loss loss_check flow verify retarded ramp_check shift shift_check
    do
        python3 -IB "$job.py" || exit 1
    done
    python3 -IB verify.py --cross
    python3 -IB verify.py --refine

The optional PDF build needs XeLaTeX and the [listed dependencies](brief/requirements.txt). Run **python3 -IB brief/build.py** then **python3 -IB brief/verify.py**. PDF bytes can depend on TeX and font versions.

## Interpreting the checks

* The rational inequalities in [ports.py](ports.py), [launch.py](launch.py), [modes.py](modes.py), [loss.py](loss.py) and [shift.py](shift.py) concern prescribed local source models. [flow.py](flow.py) uses symbolic algebra and rational test mixtures for the gravitational equations.
* [verify.py](verify.py) replays all ten sharp and four gradual cases at 1,000 label intervals per time unit, 12 angular nodes for bands and wall resolution 96. It checks the old radial value and cold tilted ratio, the signs and margins in the comparisons, sampled arrival maps, positive incidence and independent mass and energy integrals. The measured minimum sampled clock derivative exceeded 0.46 and the minimum sampled incident wall cosine exceeded 0.98.
* The refinement option tests both launch laws at $\delta=0.0036$. It varies label, angular and wall resolution separately and compares with a combined mesh of (1600, 16, 160). Across the six receiver quantities the largest fractional change was below $1.1\times10^{-6}$. Shortening the source grid from 0.80 to 0.75 alone changed these entries by less than $10^{-12}$. Closing labels at sampled nodes were below 0.71.
* The cross option uses [retarded.cpp](retarded.cpp) at (1800, 8, 480) to compare earlier and later means, density, cumulative input and work. At $K=800$ maximum fractional discrepancies were $6.89\times10^{-8}$ or less for the three sharp cases (0, 0.0035, 0.0036) and $9.81\times10^{-8}$ or less for all four gradual cases. [shift_check.py](shift_check.py) tests the translated pair independently. These are observed discrepancies. No theorem here bounds discretization error or rules out unsampled folds.
* The two implementations use the same physical assumptions. They cannot check those assumptions against nature. A later arrival, a change in source luminosity and a different absorption law can all affect a single exposure.

## Primary literature checked on 26 December 2026

* [Ben-Dayan and collaborators, Self-gravitating photon shells with a non-vanishing cosmological constant](https://arxiv.org/abs/2612.13982), submitted 8 December 2026, studies static self-gravitating configurations. Its treatment of angular support and the cosmological constant motivates checking the allowed branches. Our comparison evolves a pulse between material boundaries.
* [Gundlach, Einstein–Vlasov reduction in the massless limit](https://arxiv.org/abs/1610.08908) and [Gleiser and Ramirez, discrete angular momentum shells](https://arxiv.org/abs/0908.2401) give context for integrating over energies and representing directions. Our streams share one metric. Spherical harmonic counting at the source is a separate question from quadrature in the transport calculation.
* [Moschidis, characteristic Einstein–massless Vlasov in spherical symmetry](https://arxiv.org/abs/1812.04274) addresses a characteristic problem with reflecting AdS boundary. The moving absorber, dimensionality and hypotheses here differ.
* [Rein and Rodewis, particle-in-cell convergence for Vlasov–Einstein](https://arxiv.org/abs/math/0209336) treat a different numerical scheme and asymptotically flat problem. Their convergence result does not certify either solver used here.

The [previous archive](https://doi.org/10.5281/zenodo.25650181) documents the single-direction benchmark. No outside measurement or fitted cosmological parameter sets the target ratio.
