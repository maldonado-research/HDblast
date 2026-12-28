# Reproduction, numerical failures and sources

[Results](README.md) · [Equations](model.md) · [Uniform radial grid](uniform-note.md)

Use Python 3.12 with assertions enabled, from this study directory. Retain the adjacent [emitter study](../HDBLAST_AUTONOMOUS_SOURCE_20261228/README.md) and its dependencies in the HDblast research tree. The first four programs use the standard library. The others use NumPy, SciPy and SymPy. The report uses Matplotlib. No private input or network access is required.

    sha256sum -c SHA256SUMS
    python3 -IB angular.py
    python3 -IB pair.py
    python3 -IB lag.py
    python3 -IB audit.py
    export OPENBLAS_NUM_THREADS=1
    python3 -IB nonlinear_check.py
    python3 -IB transport_check.py
    python3 -IB compatible.py
    python3 -IB sample_patterns.py
    python3 -IB reproduce.py
    python3 -IB crosscheck.py
    python3 -IB holdout.py

The standard audit recomputes the comparisons from eight tables. The extended checks include the degree-four certificate, an independent angular sample, a fresh 320-cell run and a second solver. For the additional grids and the separate [single-history tests](ratios.md), run

    python3 -IB reproduce.py --full
    python3 -IB scan.py
    python3 -IB two_radii.py
    python3 -IB ratio_match.py

These can take many minutes. Add `--write` to the full reproduction, scan or two_radii command in a scratch copy to replace its CSVs. Run `python3 -IB brief.py` to rebuild the report. The tables were assembled from the solver outputs in batches. The smaller replay compares freshly generated 320-cell rows against the stored ones. Exact hashes identify the deposited files. Floating point tolerances in the scripts check reproducibility on similar platforms, without providing rigorous truncation bounds.

The scan has 96 evolutions with 120 radius comparisons. Its last two columns give the reflected density at 3 and the ratio at 4 relative to 3, repeated for all rows of each launch. The additional test uses 28 runs, comparing new angles and amplitudes on two grids. The matching program prints each trial and its fitted residual. These three programs are separate from the cumulative replay.

## What grows and when

[Linear data](linear.csv) contain separate unit displacement and unit velocity launches. [Growth](growth.csv) gives displacement gain every 0.002 source time units, with r0 for no return and r1 for reflection. The incoming diagnostic ray starts at the receiver at launch and follows $dr/du=-H/2$ until it meets the source. The crossing estimate 0.222409 interpolates between opposite signs of ray radius minus source radius. The continued numerical ray coordinate after crossing has no physical meaning. This timing is for the linear background. Small differences across reflected runs just before arrival can arise from numerical propagation. Compare the **no-reflection** controls to establish that a return is unnecessary for large growth.

At age 0.220, degree-three displacement gains are 598.51 and 1.02486 for A and B. At 0.52 the formal linear values are about $9.05\times10^{11}$ and 1.03245 without reflection, or $8.27\times10^{11}$ and 1.03918 with it. Degree seven co-rotation reproduces $z=1$ and the background wave. Large linear gains only describe derivatives. [Finite angles](orientation.csv) are unwrapped radians. The partner fraction of the squared orientation norm is $\sin^2\alpha$, which is not an energy fraction. The small4 and small5 columns use $10^{-12}$ rad in A. The A and B columns use $10^{-8}$ rad in degree five.

### A conservation check that loses accuracy

For solutions 1 and 2 in the same linear degree initialized by displacement and velocity respectively, write $[p,q]=p_1\cdot q_2-p_2\cdot q_1$. The [product rule and both boundary terms](transport_check.py) give

$$
 s^3c_N[z,z']+\int_s^R r^3[f,f_r] \,dr+
 \int_0^u \frac{CR^3(1-\eta)}2[f,S]_R\,du'=e^3c_N .
$$

The normalized maximum defect through age 0.15 is below 0.00035 at 640 cells. **The late check fails for A.** By 0.52 the two amplified solutions nearly align. Differences of very large products can lose the entire invariant. Normalized defects reach hundreds of billions. The replay checks that the error columns are finite and excludes them from numerical matching. A second formulation agrees on the leading amplification but cannot certify the small difference. Accurate subdominant modes require higher precision or reseparation of the two solutions during integration.

## Finite evolution and controls

[Grids](grids.csv) report maximum sampled residuals for mass on both shells, source energy, phase charge including losses, and receiver energy. At 640 cells the corresponding maxima are below $8\times10^{-7}$, $2\times10^{-9}$, $4\times10^{-10}$, $1.31\times10^{-8}$ and $9\times10^{-15}$. The [receiver table](receiver.csv) uses cubic interpolation within a strictly increasing radius or proper age. Each age comparison uses its own control at the specified radius. At $10^{-8}$ rad the two signs differ at 17 of 81 sampled radii, 4.53 through 4.69. The points are correlated samples of two histories.

| A, $10^{-8}$ rad, degree five | 160 cells | 320 cells | 640 cells |
|---|---:|---:|---:|
| Response at 4.50, inverse radius (%) | −0.129694 | −0.127951 | −0.127727 |
| [Uniform radius](uniform-note.md) (%) | −0.130395 | −0.128081 | — |

Halving the time step on the 320-cell inverse grid changes this response by less than $2\times10^{-8}$ percentage points. The uniform solver uses different variables, a different boundary iteration and an energy-based clock, sharing the fitted material and some quadrature code. Its finite degree-five comparison has a maximum absolute bilinear balance error below $5.2\times10^{-9}$ in the tested 320-cell runs. These checks address discretization and implementation. Both formulations make the same physical assumptions.

**Failed integrations.** A loose step cap of 0.00025 was insufficient during rapid motion in the quartic interaction. The [inverse solver](finite.py) tightens the cap to 0.000025 for A at seeds of at least $10^{-10}$ from age 0.36 in the main run, 0.22 in the short scan and 0.145 in the early test. The uniform check tightens earlier in the main run. In A at $10^{-8}$ the fitted clock range runs out near age 0.519. We stop at 0.50 for the large-angle comparison, 0.52 for the small seeds and 0.42 for the three additional tests. No clock extrapolation is used.

## Two ways a one-point rule fails

1. At radius 4.50 and 320 cells the [scan](scan.csv) gives +0.18596% for A at $10^{-10}$ rad and −0.05312% at $10^{-9.5}$ rad. B is near −0.03492% at both. The sign of A minus B reverses on both grids. The uniform solver gives −0.05355% for A at the second seed. **If** the continuum endpoints retain that ordering and regular solutions reach the radius continuously across the interval, some intermediate angle gives equal fractional responses. Neither equality of absolute signals nor uniqueness follows.
2. At 4.00 a cutoff of −0.36% separated A below it from B above it over the nine initial angles. This was an exploratory choice. At three larger seeds $10^{-7},10^{-6},10^{-5}$ rad, A gives −0.42311%, −0.96506%, **+0.22179%** at 320 cells. B stays near −0.24925%. The [independent check](holdout.py) gives +0.22177% for the last A case. This rejects the cutoff in the sampled model. The exercise was not blinded.

## Primary sources and related work

* [Gábor Tóth, Eigenmaps and the Space of Minimal Immersions between Spheres](https://dept.camden.rutgers.edu/math/files/Toth_025.pdf) provides the geometric context. The mixed identities here need additional checks specific to this pair of degrees.
* [Chávez Nambo, Roque and Sarbach](https://arxiv.org/abs/2310.18405) study nonspherical perturbations of Newtonian multi-field stars. [Yang, Bonga and Pan](https://arxiv.org/abs/2207.13754) study warping of membranes. These distinct systems motivate separating internal angular motion from deformation of a shell.
* [Tang and Zhang](https://arxiv.org/abs/2612.40304) consider gravitational-wave transmission in a shell setting. The scalar reflection amplitude here is prescribed. No gravitational transmission zero is used.
* Related project methods include the [single-echo ambiguity](https://github.com/maldonado-research/unified-theory-of-everything/blob/main/checkpoint_2026_12_28/response/00_READ_FIRST.md), [exterior time comparisons](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/exterior) and [charge transport](https://github.com/maldonado-research/AntiMatter/tree/main/research/rounds/2026-10-01_transport_gate). No evidence for HDblast is inferred from those projects.
* The immediate baseline is [the prepared emitter archive](https://doi.org/10.5281/zenodo.25701792) and [its GitHub change](https://github.com/maldonado-research/HDblast/pull/335). The earlier frozen-geometry direction is distinct from the subspace tested here.
