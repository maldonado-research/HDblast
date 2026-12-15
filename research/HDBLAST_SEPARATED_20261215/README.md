# Can two separated donors excite one chain?

Ricardo Maldonado · HDblast · 15 December 2026 · [Explore ten gaps](https://maldonado-research.github.io/HDblast/separated/) · [Single-region study](../HDBLAST_PARTITION_20261215/README.md) · [Zenodo edition](https://doi.org/10.5281/zenodo.25254481)

**Yes, if the two regions share the moving source and the same internal chain in this model.** A source that converts the first donor can carry an extra $1/8$ unit of kinetic energy to the second. That is enough to open a route for energy to propagate along the chain while the source stays near the second region. We call this a guided outcome. Each region taken alone with the original input would have zero probability of that outcome.

This is a limit on what can be inferred from the [one-cell result](../HDBLAST_PARTITION_20261215/selection.md). The signal can depend on two donors even when there is only one in each region. A measurement of the signal alone cannot show that the donors were in the same place.

## The model

In one dimension put a donor in each of the intervals $A=[0,L]$, $B=[L+d,2L+d]$, with $L=9.7$ and gap $d\ge0$. Contact means two adjacent intervals, with disjoint interiors. Each bit $a,b$ records whether its donor has converted to a pair of daughters. The bit flips $X_A,X_B$ allow both forward and inverse reactions. Write $N=a+b$ on each occupation basis state. The Hamiltonian is

$$
H_d=-\frac{1}{20}\partial_x^2+h-\frac18 N
 +(2|0\rangle\langle0|-1)(\chi_A X_A+\chi_B X_B).
$$

Here $|0\rangle$ is the endpoint of the **same** chain in both terms and $\chi$ denotes the indicator of the specified interval. The [half-line Hamiltonian](../HDBLAST_BAND_20261215/bath.md) $h$ has unit bonds and diagonal $1/8,65/8,65/8,\ldots$, with ground energy zero. We use a single conversion axis and no scattering between daughters. This changes more than geometry from the spin settings in the one-cell tables. Compare different gaps **within** this experiment. The calculation assumes a shared quantum environment and does not describe independent local baths or a relativistic field mediating their interaction.

Send a source of mass 10 from the left with both bits zero, an empty daughter sector and the chain in its ground state. Write $P_d$ for the final guided probability. Use a fixed normalized incident amplitude in total energy. The proofs below apply to support in $[4.98,5.02]$ unless specified. The numerical packet uses uniform energy density in the narrower interval $[4.999,5.001]$.

## Three results

1. **Every finite gap.** With only one donor present the channel is closed. With both present $0<P_d<1$. The [proof](finite.md) uses a negative spatial energy and an analytic test that the input feeds this bound mode. The statement covers packets and allows exceptional monochromatic energies.
2. **The number of modes stays fixed in the narrow window.** [Bracketing and a boundary form calculation](six.md) give exactly six spatial levels in the open chain range at every gap. The [arithmetic check](count.py) uses fractions. Changes in probability as the distance varies cannot be attributed to a change in that count.
3. **The packet signal stays positive at large separation.** Take the outgoing limit in time at each fixed gap, then let the distance grow. The [large-gap argument](distance.md) separates fields that decay across the gap from freely propagating waves. After averaging over packet energy, the first transmission with conversion followed by guided emission at B gives a strictly positive lower bound. Paths with the same accumulated phase can still interfere. The two possible states with exactly one conversion have the same wave number.

The order of limits matters. There is no claim of instantaneous transfer, a distance-independent propagation time, or convergence of the probability at a single energy.

## Size of the effect

The table shows numerical probabilities in **parts per billion**. The last column uses a comparison that retains repeated reflections but allows only the chain ground state to propagate through the gap between slabs. It retains internal excitation within each slab.

| Gap in model units | Full calculation | Ground waves only across the gap |
|---:|---:|---:|
| 0 | 2,107.04 | 12.95 |
| 0.05 | 1,109.48 | 13.03 |
| 0.15 | 1,290.35 | 12.22 |
| 0.25 | 717.85 | 12.42 |
| 0.5 | 50.54 | 12.09 |
| 1 | 12.61 | 12.94 |
| 5 | 12.83 | 12.83 |
| 20 | 11.85 | 11.85 |
| Large-gap packet limit | 12.14 | 12.14 |

[All ten finite gaps](gaps.csv) · [Finite-gap method](finite.md) · [Large-gap integration](cascade.md)

At contact, neglecting the decaying fields between the slabs misses a factor of about 163. The full probability is not monotone in the gap. At gap 1 it is slightly lower than the comparison. By gap 5 the two finite-gap calculations agree to the displayed digits, although propagation phases still matter. A fixed finite gap need not approximate the infinite-gap packet mean just because the evanescent contribution is small.

In the large-gap limit the first arrival contributes about 11.27 parts per billion. Repeated crossings increase that result by about 7.73%. A separate calculation discarding path coherence after every gap crossing gives almost the same total for these parameters. The near agreement limits the practical importance of the surviving interference here. It is no proof that dephasing is exact.

## Reproduction and limits

[The finite-gap solver](two.py) compares three spatial and quadrature resolutions. A [separate absorber method](absorb_pair.md) checks five gaps at energy 5 using continuous position and a finite chain. The largest absolute discrepancy against the longest absorbing chain was below $4\times10^{-12}$ in the reference run. The [limiting calculation](cascade.py) compares Fourier coefficients with direct phase integration. These checks do not give rigorous error bars for the probabilities. The large-gap number is calculated from the limiting formula, without extrapolating the ten finite gaps.

Run in this directory with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0, and the site folder in place. See the [workflow](../../.github/workflows/separated-regions.yml) and [replay](verify.py).

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py
~~~

[Kostrykin and Schrader](https://arxiv.org/abs/math-ph/0008022) develop a composition rule for scattering matrices on graphs. [Raju and colleagues](https://arxiv.org/abs/2404.10119) address evanescent modes in generalized wave scattering, and [Lalanne and Hugonin](https://arxiv.org/abs/2609.10076) discuss modal scattering algorithms for layers. These are methodological connections. Here the limiting step also requires controlling the continuous spectrum of the shared internal chain.

The next test is to give the two donors **independent** environments. That changes the channel structure and requires new analysis. The present examples establish no thermalization, expansion or cosmological origin. AI assisted with mathematics, code, writing and checks. The work awaits independent scientific review. [License](LICENSE)
