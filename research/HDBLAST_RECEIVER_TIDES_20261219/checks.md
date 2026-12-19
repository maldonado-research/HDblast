# Reproduction and limits

[Overview](README.md) · [Characteristic solution](evolution.md) · [Gas transport](kinetic.md) · [Result table](cases.csv)

Use a checkout containing both this directory and its [uneven-launch sibling](../HDBLAST_UNEVEN_LAUNCH_20261219). Run from this directory with Python 3.12 and assertions enabled. The first two programs need only the standard library. The rest use NumPy, tested with 2.3.5. The single-thread setting makes the many small dense matrix operations faster on the test system.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c SHA256SUMS
for job in angles junction reflection wall weyl gas gaswall directions gaugecheck compare_curvature compare
do
  python3 -I -B "$job.py"
done
~~~

Run [the metric solver](wall.py) with a finite relaxation rate by specifying both the angular degree two and the desired rate. Omitting the gamma option selects the perfect-fluid wall. The rate option controls the independent **source** response. For instance, in a writable working directory one can use

~~~sh
python3 -I -B wall.py --ell 2 --rate 1 --gamma 3 --n 35 --save sample.npz
python3 -I -B directions.py --gamma 3 sample.npz
python3 -I -B gaugecheck.py --ell 2 sample.npz
python3 -I -B compare.py --csv > new.csv
~~~

The optional [figure sources](brief/receiver.tex) use XeLaTeX, TikZ, Latin Modern fonts and NumPy. To regenerate the PDF in a writable copy of the brief subdirectory, run the following. The verification step also requires PyMuPDF. The scientific checks above do not require TeX or a PDF parser.

~~~sh
cd brief
python3 -I -B build.py
python3 -I -B verify.py
~~~

## How to read the data

In [cases.csv](cases.csv), rate is the source response rate in inverse emitter time, gamma is the constant stress relaxation rate in inverse proper time on the wall or the fluid label. The first-order emission drive starts at one. A suffix of _end denotes the background radius-6 cutoff. A suffix of _u denotes an interpolated post-launch sign change on the emission clock. Blank entries mean none found in the search. E4_r is the receiver radius at the intrinsic Weyl reversal. Read Wgap as the gap-side null projection **at the source** in this table and wall.py. In the separate optical codes weyl.py and gas.py the key Wgap instead stores the unboosted value **at the wall**, and w and z store the boosted receiver projections. The comparisons match the physical quantities explicitly.

The search uses real roots of interpolants of degree 26 and 34, ignoring the first 0.002 in launch time to avoid spurious roots near the switch. It checks opposite signs one millionth of a time unit on either side of each retained root. The gas timing curve in the PDF uses 37 metric nodes and 57 curvature nodes for 41 rates from zero through ten. These checks are numerical. They do not certify exact roots, absence of additional roots or uniqueness as parameters vary.

## Checks with different failure modes

* [angles.py](angles.py) checks angular transport and moment normalizations with rational arithmetic. [junction.py](junction.py) uses exact first variations of the displaced wall graph in 48 configurations. GitHub Actions runs these two checks and the directory manifest alongside the earlier studies.
* [reflection.py](reflection.py) reconstructs an opposite null contraction from the earlier launch metric and separately transports the derivative jump along a background ray. [wall.py](wall.py) measures that jump with one-sided radial derivatives. The zero-width first row is assigned its analytic value and omitted from the numerical comparison.
* [compare.py](compare.py) checks 14 cases, endpoint signs, short-time coefficients and the gas-rate curve. It compares two resolutions of the metric calculation and interpolates those traces onto the curvature nodes. The maximum absolute discrepancy on the selected fields in the 14 cases was below $3\times10^{-12}$ on the test machine. The separate [reverse interpolation](compare_curvature.py) samples the curvature calculation on a 39-node metric grid and includes $\Gamma=100$. The largest discrepancy there was below $2\times10^{-10}$. [weyl.py](weyl.py) and [gas.py](gas.py) use a common curvature implementation and different wall equations. Their independent counterpart is the metric calculation.
* [gaswall.py](gaswall.py) tests differences on short intervals. The fifth-order density subtraction is especially sensitive to floating point error. [gaugecheck.py](gaugecheck.py) uses [an embedded graph, warped curvature and integrated energy and momentum](gaugecheck.md). Its controls include a coordinate transformation and deliberately inconsistent flux.
* [directions.py](directions.py) follows particle paths on the induced geometry for two rates, four radii, three positions and multiple arrival directions. At 25 and 35 nodes the absolute brightness disagreement was below $6\times10^{-15}$. Deliberately changing the collision rate on the free-streaming history gave an error of about $1.3\times10^{-4}$. This test uses the same collision model.
* The [background timing calculation](../HDBLAST_CAUSAL_REPLY_20261218/order.md) and the [source construction](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) are inputs to both schemes. The numerical comparisons cannot rule out a shared error in those inputs, the stress model, or the interpretation of the junctions. Derivatives amplify roundoff. The explicit source iteration can fail for very large response rates. The wedge integration matrix has $O(n^4)$ storage.

## Relation to earlier work

[Kodama, Ishibashi and Seto](https://arxiv.org/abs/hep-th/0004160) derive bulk and boundary perturbation relations using Israel matching. [Bridgman, Malik and Wands](https://arxiv.org/abs/astro-ph/0107245) relate brane variables to perturbations in the bulk. [Cardoso and collaborators](https://arxiv.org/abs/0705.1685) numerically evolve a coupled radiation-era brane and bulk. The present comparison uses a discharging source, two identical null-dust gaps and a moving absorbing receiver. The conclusions depend on that preparation. See [the kinetic note](kinetic.md) for the constant-curvature particle transport references.

Two other research programs suggest useful controls. The [moving-receiver study](https://doi.org/10.5281/zenodo.25401842) emphasizes equal proper times and changing the matter law at matched preparation. Here we use the geodesic clock for density and spatial scalar curvature. The [weak-rate audit](https://doi.org/10.5281/zenodo.22399940) motivates testing separate contributions and injecting errors that a successful implementation should detect. No cosmological data, detection claim or microscopic rate from those projects is used.
