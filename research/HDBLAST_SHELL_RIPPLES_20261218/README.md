# Can a stable radius hide a growing distortion?

Ricardo Maldonado · HDblast · 18 December 2026 · [Illustrated brief](ripples.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#ripples)

**Yes, in a five-dimensional comparison model.** Give the shell a small uniform push and its radius can oscillate. Give it a small quadrupole distortion, stretching in one direction and flattening in another, and that distortion can grow exponentially. A calculation that enforces exact spherical symmetry misses the second possibility.

The comparison uses a thin, static, perfect-fluid shell between a regular anti-de Sitter core and a Schwarzschild–anti-de Sitter exterior of mass parameter eight. We solve for linearized gravity on both sides with a fixed conformal boundary metric. The shell emits no radiation and has no receiving wall. Units set the AdS radius and the speed of light to one. The pressure needed for equilibrium is recomputed at each radius.

## What the calculation establishes

* **[Two equilibria](radial.md).** At radius 1.81 every pressure response slope from 0.98 through 1 gives an oscillating radius and at least one growing quadrupole. At slope one its growth exponent is between 0.2747658731 and 0.2747658733 per unit shell proper time. At radius 1.80 the uniform radial perturbation can also grow.
* **[A continuous range of materials](certificate.md).** At each of these two radii the quadrupole grows for every local slope $0\le C=dp/d\Sigma\le1$. The proof uses interval enclosures at selected exponents and the exact linear dependence of the determinant on the slope. At radius 1.80 and slope one, one growing mode doubles in about 1.117 time units.
* **[A geometric test](sign.md).** A sign argument for the bulk solutions forces nonzero curvature shear for any real growing quadrupole in this model at any radius from 1.8 through 2. That argument alone does not establish a mode at every intermediate radius.
* **[Numerical spectrum](vacuum.md).** At radius 1.8 and slope one, two methods agree on a positive rate at ten angular degrees from 2 to 320. The higher degree estimates approach the local prediction. Using that prediction alone at degree two would give 1.193 instead of 0.621.

## How far does this reach into HDblast?

The [earlier calculation](../HDBLAST_EMITTER_RESPONSE_20261218/README.md) showed radial damping in a particular radiating model. The present vacuum equilibria use a different stress and outer boundary. Their exponents cannot be multiplied by the emission duration to infer a breakup time.

For the discharging source, [local gravity](local.md) and [tilted outgoing rays](flux.md) test whether metric perturbations or radiation pressure can cancel bending at leading order. With positive surface pressure, local normal emission, regular material response and a separation of scales, the frozen equations retain the short-wave growing branch. They leave the amplification at finite angular degree unresolved.

**Next test.** Evolve a small degree-two perturbation on the actual discharging solution, including the metric constraints, outgoing radiation and moving receiver. Compare its invariant curvature shear to that of a matched spherical control over the signal interval. Recover the vacuum growth rates when switching to the corresponding static boundary problem. A suppressed or oscillatory shear response would count against carrying the vacuum growth over to the emitting source. A finite thickness or anisotropic stress could change the instability. No measurement, plasma formation or explanation of the Big Bang follows from this calculation.

## Reproduce

From this directory, with standard Python 3.12, assertions enabled and a SHA-256 utility, run

~~~sh
set -e
sha256sum -c SHA256SUMS
for file in harmonic.py ricci.py enclose.py shear.py sign.py radial.py
do
  python3 -I -B "$file"
done
~~~

[Harmonic matching](harmonic.py) tests the local metric, force and gauge relations with rational data. [Direct curvature](ricci.py) constructs the metric in coordinates and evaluates all 25 components of the Einstein equations at two radii, three harmonic degrees and two independent radial data on each side using exact fractions. Reversing the shift sign deliberately fails. These are pointwise checks. The other four programs reproduce the determinant signs, a separate narrow-bracket shear check, the polynomial comparison and the two radial tests.

For optional cross-checks, the tested versions are SymPy 1.14.0, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0.

~~~sh
python3 -I -B identities.py
python3 -I -B shoot.py
python3 -I -B independent.py
~~~

The [symbolic reduction](identities.py) checks the constrained system. [Numerical integration](shoot.py) uses finite cutoffs and a determinant. The [series calculation](independent.py) uses regular endpoint data directly, independent radial variables and a different matching procedure. It also checks the monopole using the energy integral. These internal checks share a physical model and do not replace external review.

## Related work

* [Yang, Bonga and Pan](https://arxiv.org/abs/2207.13754) describe short-wave warping for membranes under compression. [Pitre, Schneider and Poisson, section VII.3](https://arxiv.org/html/2604.05980v1#S7.E121) find an angular instability even for radially stable shells in a different, four-dimensional setting. This precedent matters when interpreting the example at radius 1.81.
* [Macedo and Pani](https://arxiv.org/abs/2612.23158) report a compactness-dependent stiffness window for polar stability in a gravastar problem. The interior geometry, junction data and outer boundary must be specified before comparing stiffness thresholds.
* [Mukohyama](https://arxiv.org/abs/hep-th/0006146) treats doubly gauge-invariant perturbed matching. [Bucher et al.](https://arxiv.org/abs/hep-th/0412064) discuss Lorentz-gauge constraints at a brane. [Hu, Lan and Guo](https://arxiv.org/abs/2610.03798) work with moving junctions in black hole ringdown. Their methods motivate the moving-boundary test. Their spectra and observations do not supply data for this shell.

AI-assisted theoretical research. No priority or observational claim. [License](LICENSE).
