# Reproduce the pair study

[Study](README.md) · [Report](report.pdf) · [Project site](https://maldonado-research.github.io/HDblast/arrival/#decay)

Use Python 3.12 with the standard library and assertions enabled. Keep the neighboring [backscatter study](../HDBLAST_BACKSCATTER_20261230/README.md) in place. Run these commands from the directory containing this file.

    sha256sum -c SHA256SUMS
    python3 -IB decay.py
    python3 -IB symmetry.py
    python3 -IB resonance.py
    python3 -IB arrival.py
    python3 -IB inference.py

Each script checks the corresponding CSV. The methods and units are documented with the [flat phase space](decay.md), [spherical spectrum](symmetry.md), [pulse response](resonance.md), [first hits](arrival.md) and [inverse problem](inference.md). The labels for widths, radii and masses are local to each derivation. The parent mass is $m$, while the control code uses its own mass variable for the gravitational field.

The propagation calculation imports the existing [control](../HDBLAST_BACKSCATTER_20261230/front.py) and reads [launch.csv](../HDBLAST_BACKSCATTER_20261230/launch.csv). The control was held fixed when comparing the two boundary parameters. No sampled sky map or detector data were used. As a further check, increasing subdivisions, interpolation intervals and quadrature order to 3, 80 and 72 respectively changes the fine table by at most $8.6\times10^{-9}$ relatively in this run. To repeat that slower comparison, run the following Python from this directory.

~~~python
import csv
import runpy
calc = runpy.run_path("arrival.py")
with open("arrival.csv") as source:
    solve = calc["solve"]
    for a, b in zip(csv.DictReader(source), solve(3, 80, 72), strict=True):
        print(max(abs(float(a[k])/x - 1) for k, x in b.items()))
~~~

## Relation to the research program

The [earlier crossing study](../HDBLAST_CROSSING_20261230/README.md) found that identical stress per unit intensity could hide different trajectories. The [separate particle-orbit project](https://doi.org/10.5281/zenodo.25776343) also distinguishes a full distribution from its low moments. The sign-change argument here applies that idea to a specific family of angular probabilities. The shuffled control keeps departure fixed, following the practice of comparing alternatives under the same conditions in the [horizon response project](https://doi.org/10.5281/zenodo.22400638). These projects supply methodological comparisons only. No high-dimensional interaction strength was inferred from their results.

## Selected literature and limits of the comparison

* [Enqvist, Mazumdar and Pérez-Lorenzana, 2004](https://arxiv.org/abs/hep-th/0403044) discuss loss of inflaton energy to a warped infinite bulk. Energy leaving a brane need not reheat that brane. Our two-shell problem allows some products to reach an inner surface.
* [Langlois and Sorbo, 2003](https://arxiv.org/abs/hep-th/0306281) track emission, propagation and bounces of bulk gravitons. Their particle species and cosmological geometry differ from the scalar model here.
* [Rego and collaborators, 2013](https://arxiv.org/abs/1302.4709) compute angle-dependent production by a moving Robin mirror. Here the local source is a cubic interaction on a stationary patch in one higher spatial dimension. The Robin condition controls the mode weights.
* [Fan, Suh and Joannopoulos, 2003](https://doi.org/10.1364/JOSAA.20.000569) develop the temporal coupled-mode description of a resonance with interfering direct and resonant paths. The finite-pulse estimates require the isolated-pole approximation.
* [Liu, Zhou and Tan, 2025](https://arxiv.org/abs/2503.17968) investigate bulk geodesic sensitivity to Schwarzschild mass. This study retains the varying mass of the Vaidya control.
* [Megias, Prieto and Quiros, 2026 preprint](https://arxiv.org/abs/2607.07295) analyze a gapped continuum and isolated resonance in a warped theory. A gap could change both soft phase space and propagation. The present particles are massless and the proposed thresholds would have to be recomputed for that model.

This targeted comparison does not establish scientific priority. Independent checks of the field-to-particle approximation and the angular inverse result are particularly useful.
