# Reproduction and relation to other work

[Study](README.md) · [Illustrated report](tracking.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#tracking)

Keep this directory beside the [radiation storage study](../HDBLAST_RADIATION_STORAGE_20261226/README.md). Run from this study directory with Python 3.12, assertions enabled. The following checks need only the standard library.

    sha256sum -c SHA256SUMS
    python3 -IB baseline.py
    python3 -IB lower/lower.py
    python3 -IB upper/upper.py
    python3 -IB capacity/capacity.py
    python3 -IB pressure/pressure.py
    python3 -IB smooth/check.py

The lower and upper checks deliberately share the steering enclosures. They do not constitute independent numerical estimates of the same statistic. Use the following for separate numerical checks with NumPy and SciPy. The last command rebuilds the PDF with Matplotlib 3.10.8. Different font installations can change its bytes.

    python3 -IB numerical/launch.py
    python3 -IB numerical/bins.py
    python3 -IB brief/build.py

The pressure check uses closed-form density bounds, integer roots and concavity. The numerical launch check instead integrates the density equation and uses Gaussian quadrature. The angular-bin solver uses the earlier floating-point shape calculation. It evolves the errors, whereas the inequalities use only the target beam and positivity.

## What the literature contributes

* [Zhu et al., Applied Physics Letters 102, 103104](https://doi.org/10.1063/1.4794981) distinguish decay into external channels from internal losses. Here the residence times describe exponential **energy** release with no internal loss after routing. Matching a field amplitude decay rate would require a conversion.
* [Christiansen, Cui and Raman, arXiv:2610.33935](https://arxiv.org/abs/2610.33935) propose and simulate thermal beam steering using nonreciprocal guided modes. Direction conversion changes the premise that old directions must survive. A comparison with angle-changing modes would be a genuine alternative to the passive bound.
* [Thomas, Munk and Blinov, arXiv:2511.23462](https://arxiv.org/abs/2511.23462) study shaping single-photon waveforms by varying the excited population. This motivates checking how a desired output constrains the control that supplies it. The present construction works with mean power and an empty initial store.
* [Sustaeta-Osuna et al., arXiv:2607.22340](https://arxiv.org/abs/2607.22340) treat dispersion and loss in temporally modulated media. [Deakin and Chen, arXiv:2512.17890](https://arxiv.org/abs/2512.17890) analyze physical resources for coherent modulation. Neither the square root of an intensity nor the mathematical smoothing kernel supplies such a model.

These studies concern optical systems. No values were fitted to those papers. The distinction between source information and what a remote detector can resolve also arises in the [horizon response study](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/exterior/). Here only source angles were compared. Reusing the prior receiver contrasts would skip a necessary propagation step.
