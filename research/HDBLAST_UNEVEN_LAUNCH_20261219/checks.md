# Reproduce the calculation

[Overview](README.md) · [Two-sided metric evolution](evolution.md) · [Curvature equations](gap.md)

Use Python 3.12 or later with assertions enabled. Work from this directory. The first group uses only the standard library and runs in the repository workflow.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B jets.py
python3 -I -B metric.py
python3 -I -B first_light.py
~~~

* **[Curvature jumps](jets.py)** checks the frame terms and derivative slots in [the second-derivative test](curvature.md) by exact component operations. It does not establish regularity of the fields.
* **[Coordinate test](metric.py)** differentiates the perturbed affine metric in a local chart on the three-sphere. Rational Taylor data test the field equations used for radial evolution, including the time coefficient. A second set tests the cancellation in the [no-drive proof](metric.md).
* **[First reception](first_light.py)** solves the common-slice light travel equations by composite Simpson integration and bisection. It checks the Doppler factor and a separate mass-balance formula. See [the assumptions at the receiver](first_light.md).

The numerical group uses NumPy, tested with 2.3.5. No connection to a data service is required. Run all four commands.

~~~sh
python3 -I -B evolve.py
python3 -I -B curvature.py
python3 -I -B verify.py
python3 -I -B survey.py
~~~

To retain and independently check two grids, run the following in a scratch copy of the directory. The first command creates both files.

~~~sh
python3 -I -B evolve.py --n 19 --save gap.npz
python3 -I -B check.py gap.npz core-gap.npz
~~~

## Three routes from the same physical assumptions

1. [evolve.py](evolve.py) solves for the **two metrics** using equations (1)–(3) in [the characteristic construction](evolution.md). Chebyshev–Lobatto nodes cover the launch and return labels. Integrate along a ray from the diagonal by subtracting its primitive at the diagonal. Integrate the opposite way from the front at fixed return label. The iterations use the preceding estimates in the integrals. Only the triangle $0\le u\le v\le T$ is physical. The smooth continuation of the equations to $v<u$ supports global polynomial interpolation, so finite grids can incur interpolation error from outside the triangle. The triangular mesh below checks for that effect. The default uses 25 nodes along each axis.
2. [curvature.py](curvature.py) instead evolves the **curvature projections** on Legendre–Gauss–Lobatto nodes. The fields at the emitter follow from curvature projections and trace-free combinations, as detailed in [the curvature derivation](gap.md). This second implementation does not use the metric reconstruction. It checks two nontrivial zeros by running directly to times on each side, and compares the leading derivatives to the series.
3. [verify.py](verify.py) uses **only the physical triangular domain** with two extra return labels to differentiate near its edge. It solves the core wave equation from [the interior calculation](core.md) in place of the core metric. With $\Psi=(r/e)^{7/2}E$, $B=2\Psi_v$, it integrates $B_u=-V\Psi/2$ and $\Psi=E(u)+\int_u^v B(u,z)\,dz/2$. At the diagonal $\lambda(M+P)=cE/2-B$ and $M-P=-2(De^2G_++\kappa+\theta+3cb_K)/3$. The gap variable is shifted to $G_++3ph/2$. Backward characteristic geometry, trapezoidal radial integration and forward Heun steps all use second-order formulas. Richardson extrapolation uses $(4X_{2n}-X_n)/3$, after checking the refinement ratios. The extra labels remain earlier than the first possible return.

All three calculations use the same background, sign conventions, material law, angular normalization and initial perturbation. They provide internal replication. A shared physical assumption could still be wrong.

## Numerical checks and limitations

* [survey.py](survey.py) recomputes the six histories of the interactive figure. It checks the interpolated metric traces against the curvature calculation at its own nodes. On the tested machine the largest absolute difference over the common fields and six cases was below $10^{-11}$. In the unit-rate quadrupole, comparing ten endpoint amplitudes against the extrapolated triangular mesh with 2,048 and 4,096 steps gave a maximum difference below $10^{-10}$. The successive change ratios on the 512 through 4,096 grids were 3.976 to 4.005, rounded outward.
* [check.py](check.py) evaluates all seven independent bulk equations for the quadrupole using a three-coordinate base and a round two-sphere, two polar angles, analytic angular derivatives, spectral radial and time derivatives and a complex step in perturbation amplitude. It takes both the field arrays and the differentiation matrix from the metric grid. It accepts a vacuum coordinate transformation and detects deliberately inconsistent dust. At 19 nodes per direction the largest absolute linear residual was below $4\times10^{-10}$ on each side. The front tests also check $h_u=0$ and $\psi_u=pm/2$. Double differentiation amplifies roundoff on finer grids. At 35 nodes the largest linear residual was about $8.1\times10^{-9}$. These checks sample the active-side equations. They are not a continuum error bound.
* The rate-one quadrupole has opposite gap signs at 0.3327 and 0.3328. Degree four has opposite endpoint signs at rates 1.85 and 1.86. The example rate is in inverse units of the source clock. The numerical searches establish neither uniqueness nor a sign theorem over all times and rates. Polynomial roots near the cubic zero at launch are ill-conditioned. The six-case survey skips candidate roots earlier than 0.002, and tests late roots by separate integrations.
* The optional $X_0$ comparison in the survey suppresses the inner Weyl terms in the surface equations. It is a counterfactual. The exact AdS condition fails the full front test. The relative differences use $100(|X/X_0|-1)$ and $100(|K/X_0|-1)$. Neither the trace of a local second form nor its trace-free part is an angular average over the sphere.
* Fixed-point convergence in the continuum does not guarantee convergence of discrete iteration for every parameter. For example, the explicit iteration is poorly suited to a rate of 100 on this time scale. Use the reported small set of rates for reproduction. A stiff numerical treatment and an angular regularity analysis would be needed for much wider scans.

## Related results and scope

* [Mars and Senovilla](https://arxiv.org/abs/gr-qc/0201054) develop matching and curvature discontinuities on general hypersurfaces. [Pravda et al.](https://arxiv.org/abs/gr-qc/0401013) treat the higher-dimensional Bianchi frame formalism in vacuum. Our gap calculation retains the null matter and the layer jump.
* [Winicour](https://arxiv.org/abs/1303.6969) develops affine-null characteristic evolution from timelike data. [Mädler](https://arxiv.org/abs/1810.04743) considers two intersecting null hypersurfaces. [Bridera, Gallo and Mädler](https://arxiv.org/abs/2606.13636) give a recent hierarchical formulation in general dimension with spherical charged scalar matter. That matter law and spherical symmetry differ from this scalar harmonic on a null dust background.
* [Gundlach](https://arxiv.org/abs/2404.16720) investigates hyperbolicity difficulties in Bondi-like coordinates. Here the angular degree is fixed **before** estimating the radial equations. The convergence argument cannot control arbitrary angular data.
* The [companion gravitational-wave study](https://doi.org/10.5281/zenodo.25400740) emphasizes separating travel times from waveform distortion. We use the same emission labels for comparisons and report the tidal field at the emitter. This imports no new matter law. The [previous HDblast study](https://doi.org/10.5281/zenodo.25401369) gives the earlier launch restrictions and the separate pre-bent, already active example.

No claim of mathematical priority or observational validation follows from this comparison.
