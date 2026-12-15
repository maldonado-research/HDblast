# Enough energy, too few particles

[Study guide](README.md) · [Collision model](pooled.md) · [Count and spectrum tests](count.md) · [Directed bounds](enclosure.py) · [Numerical checks](audit.py)

**A moving two-body source can pass the earlier energy test and fail the thermal particle test by more than a factor of nine.** This calculation uses the continuous range of daughter momenta in an isotropic decay. It follows the first collision of each particle. All energy entering a collision is immediately credited to the processed component. This deliberately gives the energy test a favorable interpretation.

| At $n=\log a=0.01$ | Directed bounds | Numerical estimate |
|---|---:|---:|
| Comoving processed energy $B$ | $(5.714,5.914)\times10^{-9}$ | $5.8122174\times10^{-9}$ |
| Processed count $D$ | $(4.190,4.400)\times10^{-8}$ | $4.2909281\times10^{-8}$ |
| Energy-equivalent $c=aT/m$ | $>0.004695$ | $0.00471797$ |
| Thermal count / processed count | $>9.12$ | $9.509$ |
| Minimum energy reassignment at this count | $>76.0\%$ | about $76.84\%$ |

The reference $0.00467$ was sufficient for one cooling inequality. The estimated fraction of the emitted energy in processed particles is 8.76%, and the corresponding fraction of the count is 16.28%. The last row gives a lower limit over all possible spectra with that count and energy. The outgoing distribution has not been assumed thermal.

The moving spectrum is summed over species. A [separate quantum capacity test](pauli.md) shows that assigning the two energies equally often to a lepton and a Higgs particle would overfill the lepton states in a narrow band at an earlier time. This limits the interpretation of the classical example.

## 1. A prescribed expanding source

Use dimensionless comoving variables and the classical isotropic pool of [the binary processing model](pooled.md), including the rule that both incoming particles are removed from the unprocessed population on their first collision. There is no subsequent gain of particles in the baseline calculation. Define
$$
 h=0.01,\quad a=e^n,\quad q=20e^{-3n/2},\quad
 V(n)=C n^2,\quad C=0.000663201231,\quad
 \kappa=\sqrt{0.9996},\quad \beta=1.4773856488888.
$$
These are **prescribed** functions. The normalization takes the early coefficient from the [mixed heavy-particle example](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/first.md). It extrapolates the leading term to $h$ and uses the matter-dominated expansion envelope. We do not evolve the production field or apply the later expansion bounds to this example.

At birth time $u$ an unpolarized parent with energy $m/2$ and momentum $m\kappa/2$ emits two massless particles isotropically in its rest frame. The two comoving energies sum to $e^u/2$. Each is uniform on $[e^u L,e^u R]$, with $L=(1-\kappa)/4$, $R=(1+\kappa)/4$. This follows from the uniform rest-frame angle cosine. The single-particle injection rate is therefore $I'(u)=4e^{-u}V'(u)=8Cu e^{-u}$. Pairs from the same decay are correlated. As in a classical Boltzmann approximation, incident collision partners are sampled independently from the pooled one-particle density.

For the cross section $\sigma(s)=\xi/s$ at $\xi=16\pi$, write
$$
 K(n)=\frac{\xi\,160\beta}{16\pi^2gqa}
     =\frac{160\beta}{20\pi g}e^{n/2},\qquad g=5.1\times10^{-7}.
$$
Here $K(n)$ includes the collision coefficient, distinct from the fixed density normalization in [the count note](count.md). This is an illustrative strong cross section. We make no claim of a particular microscopic coupling. Quantum statistics of the daughters, medium screening, scattering with processed partners, formation times and inverse decays are omitted in this example.

## 2. An equation without a momentum grid

Let $Z(0)=0$ and $Z'=K(n)\int d\nu/k$ for the unprocessed number measure $d\nu$ as a function of comoving momentum $k$. A particle born at $u$ survives without collision with probability $\exp[-(Z(n)-Z(u))/k]$. Thus
$$
 \begin{aligned}
 Z'(n)&=K(n)\int_0^n 8Cu e^{-2u}
 \Phi\big((Z(n)-Z(u))e^{-u}\big)\,du,\\
 \Phi(z)&=\frac1{R-L}\int_L^R e^{-z/p}\frac{dp}{p}.
 \end{aligned}
$$
The kernel is decreasing, bounded and Lipschitz for $z\ge0$ since $L>0$. On the cone of continuous nondecreasing histories with fixed past, integration of this right side gives a nondecreasing history. On a short interval the sup-norm contraction constant is bounded by twice its length times the maximum of $K$ times $\operatorname{Lip}(\Phi)\int_0^h8Cu\,du$. Repeating the construction gives a unique solution through $h$.

Let $N=I-D$ be the surviving count. The collision factorization gives
$$
 I(n)=8C[1-(1+n)e^{-n}],\qquad D'=(Z')^2/K,\qquad B'=N Z'.
$$
Each event transfers both incident energies and increments $D$ by two particles. Both cumulative variables start at zero.

## 3. Enclosing the continuum solution

[enclosure.py](enclosure.py) uses integer arithmetic scaled by $10^{24}$ with rational bounds on input constants. The final inequalities use exact fractions. The printed decimal diagnostics are rounded for display. There are two integrations.

**Momentum.** For $z>10^{-11}$, change variables to $t=z/p$. Integrate $e^{-t}\,d\log t$ over $[z/R,z/L]$. The script encloses the endpoints by squaring the bounds on $\kappa$ and rounds the interval outwards for the upper sum and inwards for the lower sum. It tabulates both sums on a mesh starting at $10^{-14}$ and ending above $10^4$, checking that every requested interval fits. If consecutive points have ratio $1+\delta$, the log increment lies between $\delta-\delta^2/2$ and $\delta-\delta^2/2+\delta^3/3$. Multiply by the exponential at the right or left endpoint, respectively. A table on a second mesh of step $10^{-4}$ encloses the exponential by repeated directed multiplication. The step factor is bracketed by the cubic and quadratic Taylor polynomials. Beyond 32 use zero and the upper value at 32. For smaller arguments $0\le z\le10^{-11}$, use $1-z/L\le e^{-z/p}\le1$ and $9.2100<\log(R/L)<9.2104$.

**Birth times.** Divide $[0,h]$ into equal cells. To bound $Z'$ throughout observation cell $i$, sum over earlier birth cells $j<i$ using exact $\int_j 8Cu\,du$ and the exponential envelopes at cell endpoints. For an upper slope, the minimum optical increment includes just the lower sums on cells strictly between $j$ and $i$. Since $\Phi$ decreases, this gives an upper kernel. Count the full current cell at $\Phi(0)$. The resulting upper increment on cell $i$ is now known. For a lower slope, use the upper sums from $j$ through $i$ inclusive and omit births in the current cell. The factors $e^{-u},e^{-2u},e^{n/2}$ are enclosed using $1+x\le e^x\le1/(1-x)$ for $0\le x<1$ and reciprocals.

Integrate $(Z')^2/K$ between the corresponding bounds. The minimum of $I-D$ costs the right-end upper $D$ against the left-end lower $I$, clipped at zero. For the maximum reverse these choices. Multiplying by the slope bounds encloses $B'$. No interpolation between samples is required. At 1,024 cells the result yields $cD/B\le0.541 D/B^{3/4}<0.0363$. Inserting this into the [spectral inequality](count.md) gives the last two directed tests in the table.

## 4. How much number growth would be needed?

As a separate diagnostic retain the entire first-collision history. Permit an additional net particle source inside the processed pool with no change to its energy or to the incoming collision law. A uniform ceiling $\Lambda$ on net growth per particle per e-fold gives
$$
 \mathcal N(h)\le\int_0^h e^{\Lambda(h-u)}D'(u)\,du .
$$
For $\Lambda=650$, credit all entrants at the start of each cell using their upper number bounds. The result is below $3.805\times10^{-7}$, while the target exceeds $4.018\times10^{-7}$. For the law $\mathcal N'=D'+700\mathcal N$, credit entrants at the end using lower bounds. This gives over $4.578\times10^{-7}$, exceeding the target. All exponential factors are enclosed by the first 61 terms and a geometric remainder.

There is a unique constant rate that matches the count, since the integral is continuous and strictly increasing. It lies between **650 and 700 times the Hubble rate** in this example. Direct numerical integration gives about 670.63. This rate is for net particle multiplication per existing processed particle. It is distinct from the collision frequency. A physical cascade may affect both the energy and the first-collision history. Even this many particles might have the wrong spectrum.

## 5. Numerical cross-checks

* [spectrum.py](spectrum.py) integrates the kinetic equation on fixed comoving momentum grids with 512, 1,024 and 2,048 intervals. Each moving uniform source is integrated against linear cell weights, preserving its count and energy. The adaptive DOP853 integration also tests vanishing scattering and two smaller coefficients.
* [volterra_check.py](volterra_check.py) integrates over previous birth times, with exact momentum kernels expressed in terms of the exponential integral $E_1$. It iterates the optical slope on four time meshes and compares each moment against the corresponding integrated flux. At the finest mesh the midpoint slope residual was below $4.1\times10^{-11}$. The two methods agree within four parts per million on the processed count and energy.
* [audit.py](audit.py) compares all 1,048,576 calls to the two directed kernel functions at the finest mesh against numerical exponential integrals. A separate 2,048-interval slope iteration checks endpoints and interior points against the enclosures.

These are numerical checks of the proof. The model itself requires independent physical validation.
