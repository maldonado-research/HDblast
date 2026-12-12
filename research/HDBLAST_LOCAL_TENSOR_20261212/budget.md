# What transfers from the pressure studies?

In the Unified Theory of Everything project, [#5](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/9ea51c2e498aef3c6fbd6f376cf7c1f2d2b676ca/checkpoint_2026_12_12/material/HEAT.md) derives pressure and power from a common endpoint action. [#6](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/5374081a1b9cfda0b4c78e8d5e0e2eda5937f7d0/checkpoint_2026_12_12/compression/FRONT.md) tests support of a retarded response independently of modal damping. Its [replacement](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/5374081a1b9cfda0b4c78e8d5e0e2eda5937f7d0/checkpoint_2026_12_12/compression/RESPONSE.md) has bounded compressional speeds on a prescribed wall and no mirror. [#7](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/05b5492254cd8300bc701d702110e58b8e4f7e40/checkpoint_2026_12_12/compression/TRANSFER.md) tests simultaneous outputs against one budget via a minimum-norm solve. We use the last method. Their speed, energy normalization and couplings apply to a different material. None supplies a TT source.

## Joint coefficients

Let $X$ be the real Hilbert space of admissible cap-supported tensors with integrated Frobenius inner product on the unit three-sphere. For example, take the closure in $L^2$ of smooth transverse, trace-free (TT) fields supported inside the cap. Let $U$ map a field to its coefficients in the selected global orthonormal TT harmonics. Its adjoint takes a harmonic sum and projects it onto $X$. Applying only a sharp mask can destroy transversality at the cap edge. If a radial variable $u$ has inner product given by a positive Dirichlet operator $L$ and coefficient functionals $u\mapsto\int f_i u$, then the representers are $L^{-1}f_i$ with the same boundary conditions. The Gram matrix $G=UU^*$ has elements $\int f_i L^{-1}f_j$.

A target $y$ requires $y\in\mathrm{ran}\,G$. The minimum squared norm is $y^\top G^+ y$ with $G^+$ the Moore–Penrose inverse. The minimizer $U^*G^+y$ is orthogonal to $\ker U$, so any other solution has at least as much squared norm. This minimum in $X$ may be an infimum in the smooth class. The largest eigenvalue of $G$ limits every target direction. The pointwise pressure test below gives a further necessary condition.

## One local pressure budget

Following [HDblast #232](https://github.com/maldonado-research/HDblast/blob/838e82333b99b27a60532ed4d9e0839e5804547b/research/HDBLAST_TENSOR_ECHO_20261212/source.md), write spatial stress in a comoving orthonormal frame as $\rho_Y(pI/3+A)$ with $\rho_Y=E_Y/R^3$, $p=0$ or $1$ and dimensionless trace-free $A$ including the coupling. The pattern is fixed, multiplying a common temporal profile. At zero channel energy its stress vanishes.

Assume zero tangential energy flux and require the absolute principal pressures to be at most $D\rho_Y$. Taking $D=1$ tests the channel alone. Counting all the [other pressureless stores](https://github.com/maldonado-research/HDblast/blob/838e82333b99b27a60532ed4d9e0839e5804547b/research/HDBLAST_DONOR_PRESSURE_20261212/README.md) toward the dominant energy condition gives the more permissive full donor test. A fixed $A$ must pass even at the largest sampled channel share $\alpha=\max(E_Y/E)$, so use $D=1/\alpha$.

The three eigenvalues of $pI/3+A$ sum to $p$ and lie in $[-D,D]$. Convexity puts the maximum squared norm at a vertex, a permutation of $(D,-D,p)$ for $D\ge1$. Subtracting the isotropic part gives $|A|_F^2\le M=2D^2+2p^2/3$. For the same $A$ obeying both channel-only laws, its eigenvalues must lie in $[-1,2/3]$ and sum to zero. A vertex is $(-1,2/3,1/3)$, giving $M=14/9$. With eigenvalues $0,\pm\nu$, an axisymmetric axial tensor would obey the tighter $M=2(D-p/3)^2$. The table uses the general bounds.

$$
y^\top G^+y \ \le\ \int_{\rm cap}|A|_F^2\,d\Omega_3 \ \le\ M V_{\rm cap},
\qquad
\|y\|_2 \ \le\ \sqrt{\lambda_{\max}(G) M V_{\rm cap}} .
$$

## How much can enter orders 1000 through 1048?

Use the [#233 radius](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_TENSOR_BAND_20261212/causality.md) $a=0.00146$ and $V_{\rm cap}\le4\pi a^3/3<1.30360848\times10^{-8}$. For a TT field supported in the cap, including distributional transversality at its edge, take the squared concentration bound $\lambda_{\max}(G)\le9.452\times10^{-6}$. The table compares the resulting **band coefficient norm** to the illustrative one-harmonic coefficient $0.001$ in #232. That coefficient is a convenient benchmark with no observational status. All upper limits are rounded up.

| Pressure budget | $p$ | Reflector | Sampled $\alpha$ | Upper limit on $\lVert y\rVert_2$ | Upper limit divided by 0.001 |
|---|---:|---|---:|---:|---:|
| Channel | 0 | Either | — | $4.965\times10^{-7}$ | 0.0004965 |
| Channel | 1 | Either | — | $5.733\times10^{-7}$ | 0.0005733 |
| Channel, same pattern | Both | Either | — | $4.379\times10^{-7}$ | 0.0004379 |
| Full donor | 0 | Fixed | 0.0069569641 | $7.1357\times10^{-5}$ | 0.071357 |
| Full donor | 0 | Free | 0.0068535642 | $7.2433\times10^{-5}$ | 0.072433 |
| Full donor | 1 | Fixed | 0.0069586470 | $7.1340\times10^{-5}$ | 0.071340 |
| Full donor | 1 | Free | 0.0068558589 | $7.2409\times10^{-5}$ | 0.072409 |

Even the most generous of these TT limits is below **7.244%** of the benchmark. These are upper limits on source stress coefficients. They do not imply that a material attains them or predict emitted energy, a receiver rate or a detection threshold.

## Which assumptions matter?

If the local stress is only symmetric and trace-free, its TT projection can extend beyond the cap. The [coincident addition formula](https://github.com/maldonado-research/HDblast/blob/838e82333b99b27a60532ed4d9e0839e5804547b/research/HDBLAST_TENSOR_ECHO_20261212/literature.md) still gives $\lambda_{\max}(G)\le N V_{\rm cap}/(10\pi^2)$ relative to the original local stress. For the entire band $N=102980458$ gives $\lambda<0.013602$. The channel-only coefficient limits become $1.884\times10^{-5}$ for $p=0$, $2.175\times10^{-5}$ for $p=1$ and $1.661\times10^{-5}$ for one pattern satisfying both. With the full donor this weaker bound allows up to $0.002748$ and cannot exclude a band norm of $0.001$. For order 1024 alone, $N=2101242$ instead gives $\lambda<0.00027754$, keeping the coefficient norm below $0.000393$ even under each full donor budget. A source with nonzero divergence needs additional material dynamics for tangential conservation.

The launch calculation bounds support at onset, when the channel is still empty. A source that spreads afterward, changes its shape with time, draws on a spatially redistributed density or begins with prior correlations needs its own support and pressure test. The conclusions here assume one fixed pattern on the spherical background. Passing the test does not establish causal preparation, stability or validity of a finite-amplitude perturbation.

## Reproduce

Run [budget.py](budget.py) with Python 3 from this directory to regenerate [the table inputs and bounds](budget.json). It checks the hash of the [8,192-step histories](https://github.com/maldonado-research/HDblast/blob/838e82333b99b27a60532ed4d9e0839e5804547b/research/HDBLAST_TENSOR_ECHO_20261212/fine.json), the four cases and the range of the [sampled peak shares](https://github.com/maldonado-research/HDblast/blob/838e82333b99b27a60532ed4d9e0839e5804547b/research/HDBLAST_TENSOR_ECHO_20261212/tensor.py#L136-L137). The calculation uses rational bounds and rounds square roots upward. It takes the TT concentration limit and numerical histories as inputs. It does not certify the histories between samples or repeat the spectral proof.

~~~sh
python -I -B budget.py --output /tmp/budget.json
~~~
