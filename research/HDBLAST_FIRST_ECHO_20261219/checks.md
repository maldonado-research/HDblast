# Reproducing the first return

[Summary](README.md) · [Results table](cases.csv) · [Metric method](evolution.md) · [Curvature method](curvature.md)

Use the repository checkout or cumulative archive with the earlier studies beside this one. The metric and curvature programs reuse the [receiver](../HDBLAST_RECEIVER_TIDES_20261219) and [launch](../HDBLAST_UNEVEN_LAUNCH_20261219) implementations. The interval code uses the earlier [causal](../HDBLAST_CAUSAL_REPLY_20261218), [emitter launch](../HDBLAST_EMITTER_LAUNCH_20261218) and [static emitter](../HDBLAST_STATIC_EMITTER_20261218) folders. Use Python 3.12, assertions enabled. The first four programs use the standard library. The others require NumPy, tested with 2.3.5. Run here.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c SHA256SUMS
for job in clock clock_bounds transmission leading
do
  python3 -I -B "$job.py"
done
for job in echo curvature compare rates inverse inverse_weyl noise noise_weyl
do
  python3 -I -B "$job.py"
done
~~~

To explore the response at a specified time run

~~~sh
python3 -I -B echo.py --ell 2 --rate 1 --end .65
python3 -I -B echo.py --ell 2 --rate 1 --gamma 3 --end .65
~~~

Omit gamma for a perfect radiation fluid. Gamma zero denotes free streaming. The gas closure is used only at degree two. The source rate controls the passive marker relaxation independently. With no end argument the solver evaluates the limit from the early side. Additional arguments beyond the tested cases are exploratory.

## Checks and expected scales

* [clock.py](clock.py) traces background light rays in both directions. [clock_bounds.py](clock_bounds.py) checks intervals using outward rounding and degree-nine Taylor steps with bounded remainders. This certification covers the stated background events and yields. It does not certify the perturbation tables.
* [transmission.py](transmission.py) and [leading.py](leading.py) check Taylor identities with exact rational coefficients. [rates.py](rates.py) checks short time ratios by changing the sector and its relaxation rate. Subtract the changes from the smooth solution when comparing tiny responses. Rounding two full powers independently can erase the seventh-order term.
* [echo.py](echo.py) uses affine metric variables on Chebyshev grids. [curvature.py](curvature.py) evolves Bianchi variables with Legendre grids. Both use the same equations of state and background parameters. The latter independently evaluates the incoming tide from its own wall and gap solutions. The metric method uses a short wall interval through label 0.105. The curvature method interpolates the longer receiver solution through radius 6. Bulk discretizations, quadrature and linear variables differ.
* [compare.py](compare.py) runs nine matched histories. The metric calculation compares 23 and 31 nodes, and a separate 27-node solution through 0.65. The second implementation uses 29 nodes with 63 at the receiver. On the test system maximum absolute differences were below $2\times10^{-12}$ under metric refinement and $1.1\times10^{-12}$ between implementations over the compared traces. The direct local power differences agreed to better than $4\times10^{-19}$. These are numerical comparisons. The jump and induced-curvature residuals were below $1.4\times10^{-12}$. Tolerances in the scripts allow for platform differences.
* [inverse.py](inverse.py) fits and replays the local alternative, then injects an additional drive in the presence of the echo. [compare.py](compare.py) also uses intrinsic tides and powers from the curvature solver as inputs to the metric inverse. The maximum absolute error recovering the imposed zero extra drive and the metric wall shear was below $9\times10^{-17}$. [inverse_weyl.py](inverse_weyl.py) reconstructs the incoming null tide with a second choice of variables. [noise.py](noise.py) tests the conditioning of the sampled shear reconstruction. [noise_weyl.py](noise_weyl.py) repeats the calculation on the second grid for shear and curvature. All comparisons presuppose prior knowledge of the spherical solution and early history.

## Reading the table and the brief

The 54 rows in [cases.csv](cases.csv) use six emitter labels per case. The first six cases are fluid solutions at degrees 2 and 4 with marker rates 0.25, 1 and 4. The remaining three use degree 2 and marker rate 1 with gas relaxation rates 0, 3 and 100. The last label denotes a limit and carries no implication of finite reception there.

Each row gives the emitter clock u, the corresponding incoming signal's earlier wall departure label, and the wall age and radius at that departure. The prefixes base_, full_ and change_ denote the reference, physical result and directly evolved difference. Wgap and Wcore are null tidal coefficients on the two faces of the source. Electric denotes the intrinsic electric Weyl coefficient. K and Z are curvature and strain potentials. Power and patch are the emitted power per physical area and per original material area, respectively. The final quantities are the marker density perturbation nu and its drive F. All angular coefficients use the source normalization in [the derivation](evolution.md). To regenerate the table in a scratch copy run compare.py with the --write option. Its last digits may vary across machines.

For the optional [illustrated brief](echo.pdf) see [build requirements](brief/requirements.txt). In a writable copy run the builder and figure checks.

~~~sh
python3 -I -B brief/build.py
python3 -I -B brief/verify.py
~~~

## Context and alternatives

[Ishibashi and Ishihara](https://arxiv.org/abs/gr-qc/9704058) solved a coupled domain wall and gravitational wave problem using Israel matching. [Seahra](https://arxiv.org/abs/hep-th/0602194) developed characteristic evolution for bulk waves with a moving boundary. [Remazeilles](https://arxiv.org/abs/0807.4238) discussed the retarded response of an expanding brane to bulk gravitons. These works motivate solving for the moving boundary and its past domain of dependence. Their matter models and bulk geometries differ from this one.

Recent black-hole calculations also illustrate why an echo requires a specific propagation model. [Hu and collaborators](https://arxiv.org/abs/2610.03798) treat scattering and sidebands of an oscillating shell. [Abedi](https://arxiv.org/abs/2611.41157) considers a narrow transmission band and a re-formed surface near a horizon. Neither a periodic shell nor a reflecting surface close to a black-hole horizon is assumed here. Those preprints supply no empirical confirmation of HDblast.

Two companion projects suggested controls. [Matched clocks and changes in compressibility](https://doi.org/10.5281/zenodo.25401842) motivate the equal-age comparisons. The [horizon response study](https://doi.org/10.5281/zenodo.22400638) motivates fitting an alternative explanation and checking what additional data separate it. The present work uses no observational likelihood or black-hole parameter estimates from those studies. We make no claim that these methods or leading powers are unprecedented in the literature.
