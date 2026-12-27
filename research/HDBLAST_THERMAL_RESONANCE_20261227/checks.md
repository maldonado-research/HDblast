# Reproducing the thermal resonance study

[Study](README.md) · [Report](thermal.pdf) · [Interactive calculation](https://maldonado-research.github.io/HDblast/arrival/#thermal-resonance)

Keep the research directories together. The first four calculations use the Python 3.12 standard library with assertions enabled. The capacity check imports the preceding [source bounds](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.py). Run from this folder.

    sha256sum -c SHA256SUMS
    python3 -IB force.py
    python3 -IB angular.py
    python3 -IB bank_bound.py
    python3 -IB capacity.py

The scripts check numerical inequalities in the written proofs. The force test uses 100,000 equal quantile intervals and 80 time cells. The directional test uses a fixed central region and two disjoint time samples. The spectral test bounds every center using the spacing and maximum power of individual thermal carriers. It verifies the classification of all 401 integer settings on the interactive chart. The covariance test uses two nested time windows and a separate sine window. The assumptions and the analytical steps require independent assessment.

The following numerical checks use NumPy and SciPy. A single BLAS thread is sufficient.

    python3 -IB pole_scan.py
    python3 -IB startup.py
    python3 -IB moment_check.py

The scan uses FFT convolution and a direct field sum at selected centers. The launch example integrates each complex amplitude from zero on three meshes. The last check solves the unsmoothed density equation and integrates the angular moments without importing the rational implementation. Rebuild the report with Matplotlib using **python3 -IB brief/build.py**. Font and library versions can change the PDF bytes.

## Primary sources and applicability

* [Beutel, Zhou and Fan, arXiv:2611.25181](https://arxiv.org/abs/2611.25181) analyze relationships between direct scattering and resonant couplings. Our two-port calculation checks energy conservation explicitly. A rotation granted at zero cost in an envelope model still needs a physical realization.
* [Corsaro, Alù and Forestiere, arXiv:2606.24658v2](https://arxiv.org/abs/2606.24658v2) derive broadband absorption limits for electrically small single-mode scatterers. Their material assumptions differ from those here. The thermal center count follows from the explicit response and spherical spectrum.
* [Wang, Li, Mirmoosa and Wang, arXiv:2611.38686](https://arxiv.org/abs/2611.38686) report an electromagnetic experiment using temporal modulation to exceed a stationary absorber bound. This motivates treating a changing drive separately. The force inequality explicitly allows varying detuning and rotation within the stated limits.
* [Zhang, Hsu and Miller, arXiv:1810.02727](https://arxiv.org/abs/1810.02727) and [D. A. B. Miller, arXiv:2608.12578](https://arxiv.org/abs/2608.12578) discuss wave brightness and limitations on concentration. The full-history thermal covariance ceiling used for the amplitude count is an additional assumption.
* The [earlier HDblast study](https://doi.org/10.5281/zenodo.25672924) supplies the pressure limit, two-port control and thermal conventions. A separate [surface-response example](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal) motivates checking angular information independently of total power. No detector results or fitted parameters are transferred.

These references provide context and tests of methods. None supplies observational evidence for the cosmological hypothesis.
