# Verification and scope

[Study](README.md) · [Proof](reduction.md) · [Search](search.md) · [Thermal comparison](entropy.md) · [Data](cases.csv)

Use Python 3.12, with assertions enabled. Run inside this study directory. The first five calculations need only the standard library. The search additionally uses g++ with C++17. The second group uses NumPy and SciPy. Tested with g++ 14.2, NumPy 2.3.5 and SciPy 1.17.0. No download is required by the solvers.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c SHA256SUMS
for job in cost reduction interior material entropy verify
do
  python3 -IB "$job.py"
done
for job in independent match thermal_check
do
  python3 -IB "$job.py"
done
python3 -IB verify.py --independent
~~~

For a new table run the following. Keep the original CSV for comparison.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror window.cpp -o window
./window 256 1e-8 > new.csv
./window 512 1e-9 1.2203934
~~~

To rebuild the illustrated brief use XeLaTeX, the packages in [the source](brief/pressure.tex) and [these Python dependencies](brief/requirements.txt). Byte identity depends on the font and TeX installation.

~~~sh
python3 -IB brief/build.py
python3 -IB brief/verify.py
cmp pressure.pdf brief/pressure.pdf
~~~

## Reading the evidence

* [cost.py](cost.py) tests the pressure of the earlier schedule, right-hand feasibility and visible time limits. [reduction.py](reduction.py) and [interior.py](interior.py) use rationals for elementary proof constants. The comparison theorems also use the analytical argument and earlier background bounds. The scripts do not formalize the proofs.
* [material.py](material.py) checks the constant-deficit evolution against the exact source solution. [entropy.py](entropy.py) checks comparison margins, entropy balance, source time by quadrature and two independent integrations at different step sizes. [thermal_check.py](thermal_check.py) evolves the entropy explicitly on the other clock. With a cap of two on temperature times entropy per energy the two calculations give a mean ratio of 1.0329158850.
* [verify.py](verify.py) builds [window.cpp](window.cpp) in a temporary directory, checks all 13 rows, repeats at double resolution and brackets the [target](match.md). The largest change in mean ratio was below $10^{-11}$. Its optional cross-check compares seven rates with [independent.py](independent.py), which solves for stationary turns by differentiating the response. [match.py](match.py) inverts the mean independently. These are convergence tests. They do not provide interval enclosures for the trajectories.
* In the [CSV](cases.csv), turn, floor_age, cap_age and opening_fraction describe the ray that begins the rise, the onset of zero power, the return to full power and the fraction at opening. The ages use the wall clock. A blank floor_age means no dark interval. The emitter age at the turn is turn_u. The density and yield ratios compare the final values, including history before opening. Heat and work cover the exposure only, per solid angle. The last two columns are the numerical upper estimate divided by the reference mean and the count of interval subdivisions.
* All notes use local definitions. The power cap per emitter area is $f$ in [cost](cost.md), $J(\Sigma)$ in [material](material.md), and $g(b)/(2e)$ in [reduction](reduction.md). The actual power is $\alpha f$. The full pressure range is $D$ in cost, $h$ in material and $w$ in reduction. The actual deficit in material and entropy is $(1-\alpha)h$. The entropy allowance $C$ is unrelated to the junction constant $2A-1/A$.

## Physics checks and limits

The [junction](../HDBLAST_STATIC_EMITTER_20261218/source.md) implies $p_e/\Sigma\ge[(2A-1/A)/b-1]/3>0.56^2$ using $b<1.865$ after the cut. Thus the [previous local bending calculation](../HDBLAST_SHELL_RIPPLES_20261218/local.md) still has a positive leading growth coefficient $\sqrt{p_e/\Sigma}>0.56$ if changes in the matter and radiation leave its principal derivative terms intact. The pressure limit does not cure that local obstruction. Global modes, finite thickness, additional stresses, constraint propagation and a complete perturbation problem remain open.

* [Gonçalves](https://arxiv.org/abs/gr-qc/0212124) analyzes relativistic timelike shells in vacuum. [Horvat and Ilijić](https://arxiv.org/abs/0707.1636) distinguish energy conditions and sound-speed tests in a gravastar setting. Neither supplies the variable pressure of this radiating source.
* [Pitre, Schneider and Poisson](https://arxiv.org/abs/2604.05980) investigate even-parity instabilities of a static fluid shell with Minkowski interior and Schwarzschild exterior. [Serantes](https://arxiv.org/abs/2612.02945) derives transport bounds for linear response in relativistic hydrodynamic models. Their different geometries and assumptions preclude transplanting their mode rates to this problem. They motivate testing angular stability and a causal material law separately.
* [Nation, Blencowe and Nori](https://arxiv.org/html/1009.3974#S3) give the one-way channel flux relations used in [the thermal test](channels.md). Those relations are an extra hypothesis here. A direct comparison would require a source spectrum, angular distribution, physical normalization and entropy accounting.
* The companion [gravitational wave study](https://doi.org/10.5281/zenodo.25401842) and [alternative-response study](https://doi.org/10.5281/zenodo.22400638) inform the choices to match clocks and compare competing mechanisms at the same output. No physical parameters or observations are borrowed from either.

The model predicts different opening fractions and final densities for specified source laws. A simulated or independently derived realization with a larger integrated signal must violate at least one relevant assumption or expose a calculation error. There is no identification of this window with an astronomical detector, temperature or redshift.
