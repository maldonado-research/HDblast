# How fast can the radial pair disappear?

[Study](README.md) · [All grids](speed.csv) · [Reproduction](speed.py) · [Initial populations](../HDBLAST_BLOCKS_20261229/weights.csv) · [Field spectra](../HDBLAST_PROBE_20261229/release.csv)

**At three levels the offset preparation needs at least 0.009279 of absolute quartic area to come within trace distance 0.01 of a thermal mixture on level two.** This necessary condition holds with all phases retained. A separate test on the whole field excludes every single Gaussian state within distance 0.15895 of that preparation at any area, for every finite number of levels with the same initial state. Global memory can coexist with local equilibration.

## A bound independent of pulse shape

Use the [normal ordering and angular average](../HDBLAST_BLOCKS_20261229/local.md) of the local model, with full levels $n=1,\ldots,M$ and $M\ge3$. Write $H=H_0+\kappa(\eta)W$, $H_0=\sum_{ni} n a_{ni}^\dagger a_{ni}$, $W=\int {:}\phi^4{:}\,d\Omega/(2\pi^2)$ in the Schrödinger picture. The pump has been disconnected and traced out. Append vacuum above level three. Allow a prescribed real switch, arbitrary free delays and coherences, with no measurement. Assume a unitary propagator satisfying the weak evolution equation on finite Fock vectors. The calculation also holds for an orthogonal occupation projection of this Hamiltonian retaining the test vector and respecting the symmetries below, with the corresponding initial probabilities and spectrum. No upper occupation bound enters the estimate.

Set $B_i=b_i^\dagger$ for the four level-two creators. The test vector $|e\rangle=(B\cdot B)|0\rangle/\sqrt8$ has all other levels empty. Its weight $p$ starts at the recorded $(0,2,0)$ population because the preparation has a single radial state there. Its free energy is four. At any time the marginal probability $p_s$ for the same pair with other levels unrestricted obeys $p_s\ge p$. Let $\lambda$ bound the largest eigenvalue of the field state. Field-only unitaries preserve this bound.

With $Q=|e\rangle\langle e|$ and $v_M=\|(1-Q)W|e\rangle\|$, the free commutator vanishes and Cauchy–Schwarz gives

$$
 |p'|\le 2|\kappa|v_M\|(1-Q)\rho|e\rangle\|
 \le 2|\kappa|v_M\sqrt{\lambda p-p^2},
 \qquad \rho^2\le\lambda\rho .
$$

Thus $\alpha(p)=\arcsin\sqrt{p/\lambda}$ can change by at most $v_M A$, where $A=\int|\kappa|\,d\eta$. Integrate on the interior of the probability interval and extend to the endpoints by continuity. For every test requiring $p_s\le b\le\lambda$,

$$
 A\ \ge\ \frac{[\alpha(p_{\rm initial})-\alpha(b)]_+}{v_M}.
$$

The spectral factor sharpens the estimate with $\lambda=1$. The speed is a bound on instantaneous change. Saturation along an entire trajectory is an additional control problem.

### Evaluating the matrix element exactly

Let $C_u$ be the creation part of the field at the unit vector $u$ on $S^3$. Its level-two part is $B_u=u\cdot B$. Using harmonics normalized to unit mean square and the addition formula gives

$$
 C_u=\sum_{ni}\frac{Y_{ni}(u)a_{ni}^\dagger}{\sqrt{2n}},
 \qquad [C_u^\dagger,C_v]=F(z)=\tfrac12\sum_{j=0}^{M-1}U_j(z),
 \qquad z=u\cdot v .
$$

Here $U_j(\cos t)=\sin((j+1)t)/\sin t$. The degree $n-1$ zonal kernel is $nU_{n-1}$, with value $n^2$ at coincidence. Acting once with the normal-ordered vertex gives the angular average of

$$
 \left(C_u^4 B\cdot B+8 C_u^3 B_u+12 C_u^2\right)|0\rangle/\sqrt8 .
$$

These three terms have six, four and two particles. Contracting creators against annihilators at $v$ gives their squared norms after averaging over $z$ with density $2\sqrt{1-z^2}/\pi$.

| Particles | Integrand | Mean at $M=3$ |
|---|---|---:|
| 6 | $24F^4+48zF^3+36F^2$ | 147 |
| 4 | $48zF^3+144z^2F^2$ | 114 |
| 2 | $36F^2$ | 27 |

For example the six-particle terms count two, one or zero contractions directly between the two residual pairs. The diagonal overlap is three since the level-two part of $\int C_u^2$ is $B\cdot B/4$ in average measure. Subtract nine from the sum to obtain $v_M^2$. Orthogonal compression retaining $e$ can only reduce this norm. The calculation yields $279,639,2625/2,7740$ for $M=3,4,5,8$. All averaged terms are nonnegative by the product rule for $U_j$ and $\langle F^2\rangle=M/4$, hence $v_M^2\ge18M-9$. This area floor vanishes as the angular cutoff grows. The limit gives no continuum speed estimate.

### Thermal mixtures on level two

Use trace distance $T=\|\rho-\sigma\|_1/2$. Consider any mixture of free thermal products with common geometric ratio $0\le q<1$ among the four oscillators in each component. Requiring $T\le\epsilon$ on this marginal gives two useful choices of $b$.

* At $M=3$, inversion $u\mapsto-u$ flips only level two. The Hamiltonian and the initial even support keep that level even. In a thermal component $p_s=q^2(1-q)^4$ and $p_{\rm odd}=4q(1+q^2)/(1+q)^4$. Thus $p_s\le C p_{\rm odd}$ with $C=1024/19683$, by maximizing $q(1-q^2)^4/4$. The [pair and parity effect](../HDBLAST_BLOCKS_20261229/obstruction.md) $(|s\rangle\langle s|+C\Pi_{\rm even})/(1+C)$ gives $b=(1+C)\epsilon$.
* At $M\ge4$, inversion flips other levels too. Use the pair event alone and $\max_q q^2(1-q)^4=16/729$, giving $b=16/729+\epsilon$.

| Full preparation | $M=3$, exact match | $M=3$, $T\le0.01$ | $M=5$, exact match | $M=5$, $T\le0.01$ |
|---|---:|---:|---:|---:|
| Centered | 0.019680 | 0.013140 | 0.004709 | 0.003797 |
| Offset | 0.016904 | 0.009279 | 0.002701 | 0.001633 |
| Ground control | 0.018456 | 0.011576 | 0.003916 | 0.002956 |

Entries are lower bounds on $A$, rounded down on the recorded inputs. On the [conditional expanding branch](../HDBLAST_PROBE_20261229/clock.md), less than 0.36 of conformal time remains after release duration 0.15. The three-level offset case thus requires mean $|\kappa|>0.02577$ for $T\le0.01$. Supplying that coupling, its work and a sufficiently long interval requires a physical source.

## A separate test on the entire field

Total particle parity survives the quartic switch even when neither particle number nor free energy is conserved. Assume exact even initial support as in the recorded pair preparations. Any mixture of these unitary histories also retains even support and $\rho\le\lambda I$ for a common input bound. The following tests compare the **whole field** with unrestricted target states on the full oscillator space.

**Mixtures of free thermal products or coherent states.** Every component has mean parity at most its vacuum probability. These quantities are $\prod_i(1-q_i)/(1+q_i)$ and $\prod_i(1-q_i)$ respectively for independent geometric occupations, or $e^{-2I}$ and $e^{-I}$ for coherent intensity $I$. The effect $\Pi_{\rm even}-|0\rangle\langle0|/2$ has expectation at most $1/2$ in any such mixture and at least $1-\lambda/2$ in the evolved field. Hence $T\ge(1-\lambda)/2$.

**Single Gaussian states including squeezing.** By [Williamson decomposition](https://doi.org/10.2307/2371062) and its [Gaussian implementation](https://arxiv.org/abs/1110.3234), write the target as a product of thermal states transformed by a homogeneous Gaussian unitary and a displacement. Take $X=a+a^\dagger$, $P=(a-a^\dagger)/i$, so $[X,P]=2i$ and the vacuum variances are one. The homogeneous unitary commutes with parity because its generators are quadratic. In the thermal basis let $s=\prod_i(1-q_i)$ be the largest eigenvalue. Summing squared geometric probabilities gives the purity

$$
 r=\prod_i\frac{1-q_i}{1+q_i}\le\frac{s}{2-s},
$$

since $\prod_i(1+q_i)+\prod_i(1-q_i)\ge2$. Without displacement the mean parity equals $r$. For a displacement moved through the unitary into the thermal basis, with coherent amplitudes $\beta_i$, the mean parity becomes $r\exp[-2\sum_i|\beta_i|^2(1-q_i)/(1+q_i)]$. Indeed each thermal component is a Gaussian mixture of coherent amplitudes $z$ of variance $q/(1-q)$, as seen by expanding the coherent states and integrating the phase and radius. Integrating $e^{-2|z+\beta|^2}$ gives the stated factor, including vacuum by continuity.

The target odd probability is therefore at least $f(s)=(1-s)/(2-s)$. Its top eigenprojector also gives distance at least $s-\lambda$. For a centered target that eigenvector is even, so its projector can be added to the odd projector whenever $s>\lambda$. Consequently $T\ge f(s)+[s-\lambda]_+\ge f(\lambda)$, using $-1\le f'(s)<0$. With arbitrary displacement take the larger of the two tests. Minimizing $\max(f(s),s-\lambda)$ at the crossing gives $T\ge (3-\lambda-\sqrt{4+(1-\lambda)^2})/2$.

| Full preparation | Thermal or coherent mixtures | Single centered Gaussian | Single arbitrary Gaussian |
|---|---:|---:|---:|
| Centered | 0.057406 | 0.102988 | 0.055759 |
| Offset | 0.173977 | 0.258135 | 0.158956 |
| Ground control | 0.099999 | 0.166666 | 0.095012 |

The single-Gaussian tests do not extend by this argument to mixtures of squeezed states. Conditioning on conserved parity or singlet charges changes the equilibrium comparison. An interacting bath, a residual pump coupling or odd interaction terms can change the hypotheses. The ground control also shows substantial separation, so the effect cannot identify a blast.

## Checks and numerical scope

Run **python3 -IB speed.py** in this folder. Add **--write** to regenerate the table. The script integrates polynomials using both ordinary powers with even moments $\binom{2k}{k}/[4^k(k+1)]$ and Chebyshev multiplication $U_iU_j=\sum_{k=0}^{\min(i,j)}U_{i+j-2k}$. It independently expands the 14 Cartesian creators and integrates sphere monomials at $M=3$. The displaced parity formula is also checked directly in the number basis for 16 pairs of geometric ratio and displacement intensity. The diagonal element of $D(-2\beta)$ from normal ordering is $e^{-2|\beta|^2} L_n(4|\beta|^2)$ with $L_n$ the Laguerre polynomial. Summing the first 144 terms with alternating parity leaves an absolute tail at most $q^{144}<10^{-17}$ on this grid. The floating-point comparison uses tolerance $10^{-15}$.

Square roots use integer enclosures. For $\arcsin\sqrt y$ the first 20 terms after factoring out $\sqrt y$ have remainder at most $y^{20}/(1-y)$ since every coefficient is at most one. All floors are rounded down and checked across twelve recorded preparations. The recorded decimals for the population and squared largest Schmidt coefficient are numerical inputs. The bounds inherit their discretization and normalization errors.
