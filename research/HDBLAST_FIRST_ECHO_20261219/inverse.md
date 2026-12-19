# Can a change in the emitter imitate the returning tide?

[Study](README.md) · [Forward calculation](evolution.md) · [Inversion](inverse.py) · [Sensitivity check](noise.py)

**Power alone cannot distinguish a returning gravitational wave from a freely timed change of the source drive.** Adding the intrinsic electric Weyl tide on the emitter fixes both the extra local drive and the incoming shear history in the specified linear model. This is an identifiability statement with two complete histories, common initial data and known background. It does not identify the origin of an arbitrary incoming wave.

## The experiment

Take differences from the same smooth reference, starting at first return. Keep the emitter at background radius $e=1.8$. All changes are first variations in one fixed harmonic with $\ell\ge2$. Give a competing model a single freedom to modulate the discharge locally. Allow a new additive function $f(u)$ in the first-order drive $F=y+f$, with the passive marker still obeying $\dot y=\rho(\nu/4-y)$ and known constant $\rho$. This changes the emission power and the associated normal reaction together. There is no independent variation of tension, equation of state or emission direction. All initial differences on the emitter and in the core vanish.

Let $P$ denote the difference in local power per physical area at equal material age and $W$ the change in the induced four-dimensional electric Weyl coefficient. In this note $P$ is unrelated to the mixed bulk curvature projection of the same letter in [the transmission calculation](transmission.md). Put $T(u)=-\int_{u_*}^u q(s)\,ds/2$. The surface and intrinsic curvature equations imply
$$
 \begin{aligned}
 P&=\Sigma[(j-8\Sigma)(q+jT)+F],\\
 2W&=-q/2-\dot Z-\psi_0.
 \end{aligned}
$$
To see the second relation, the trace-free time-time tidal projection on the emitter is $-q/2-\dot Z$. It contains the Hessian of the lapse and the derivative of the strain. The spatial contraction is $-\psi_0$ because the background strain vanishes and the Hessian part on a single spatial cut is an angular relabeling. Their half-sum is the electric Weyl tensor of the induced metric. Its spherical value vanishes, so clock shifts do not change its first variation. The [core Gauss identity](transmission.md) checks this result independently.

## Exact ambiguity with one history

When only $P$ is given, solve for the drive at every step,
$$
 F=P/\Sigma-(j-8\Sigma)(q+jT).
$$
The density is bounded away from zero on this compact interval. Substitution into [the forward equations](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) leaves a bounded linear evolution with a prescribed source. Choose zero incoming difference data at $u_*$. The resulting solution and $f=F-y$ reproduce the specified power. A precomputed $f$ can then be replayed as an ordinary input, with no knowledge of the instantaneous power. For a physical return with $P=O(t^5)$ in $t=u-u_*$, the extra drive starts at order five. The surface state and the two shear profiles have zero initial differences. The direct $F$ terms give $q,\theta,b_K=O(t^6)$, while the bulk shear sources integrate their induced changes. In particular this local forcing cannot generate the order-one **time derivative** of $W$ of the incoming wave at first contact.

The alternative uses a different incoming boundary condition. It is not a second solution of the identical, fully specified wall and launch problem. A late change of drive cannot cancel a wave already on its way. The purpose is to test what one could infer without fixing the incoming characteristic data.

## Reconstruction with two histories

For compatible smooth input differences $P,W$, use the following order of operations.

1. Integrate $\dot Z=-2W-q/2-\psi_0$ from zero. Evolve the core shear $G_-$ with zero initial difference and the other surface variables with the formula for $F$ above. The inner optical condition fixes $K=Z-e^2G_-|_0$. Only core and emitter data are required. Recover $y$ by its linear equation and subtract it to get $f$.
2. The outer optical condition gives $G_+|_0=(Z+K)/e^2$. For a ray hitting the emitter at $v$, integrate the outer transport equation **backwards** in $u$ from $u=v$. At each $u$, its radial integrals use $u\le v'\le v$. This determines the shear on the return cut $u=u_*$.
3. Continue backwards at fixed $v$ until the wall departure $u=s(v)$. The emitter terms in this strip are zero in the difference calculation. All needed radial integrals have $u_*\le v'\le v$. Their endpoints lie inside the domain since $s$ is increasing. Evaluating the recovered shear there gives the wall's $\Delta G_{\rm wall}$ in the common affine normalization.

To justify uniqueness and continuous dependence for each fixed degree, the first step is a linear Volterra evolution. On the core triangle the spatial integrals, diagonal traces, division by $\Sigma$ and coefficients are bounded on continuous data. Iterating from the common initial cut bounds successive differences by a constant times $(C\Delta u)^k/k!$ at iteration $k$. In step two use the largest error anywhere on the triangle at times $u'\ge u$. Each pass is bounded by an integral of that error from $u$ to the final time, since each individual ray ends no later than that time. The same estimate applies on the earlier strip with end $u_*$. This yields the backwards factorial bound and a finite sup-norm gain. Values of $P,W$ suffice for this inversion. Inferring $W$ itself from measured metric derivatives is a different problem. No estimate uniform in degree or in an arbitrary future interval follows.

Only the effective incoming data are determined. The same recovered boundary history can come from different bulk or wall physics. In particular the inverse by itself cannot distinguish a finite gas from an additional incoming gravitational source, measure the number of dimensions or justify the presence of a plasma.

## Numerical counterexample and sensitivity

In the unit-rate fluid quadrupole, at the limiting emission label, the two power changes are both $3.7586435\times10^{-8}$. The true return gives $W=-1.0215778\times10^{-3}$. The mimicking drive has endpoint $f=6.6765407\times10^{-7}$ and produces $W=-1.1559530\times10^{-10}$. The replay power agrees at the 29 nodes within $2\times10^{-20}$. These are dimensionless harmonic coefficients with unit launch normalization. The near equality of the powers is imposed by construction.

[The inverse tests](inverse.py) also mix the true echo with $f=0.06t^2\cos(7t)$ and separately recover both inputs. [Cross-validation](compare.py) supplies the two histories from a different curvature solver. The latter breaks the identity between encoding and decoding on the same numerical grid.

For an error test, fix first contact and perturb every other sampled value independently. For each channel take the input error bounded by $\epsilon$ times the largest absolute value of its **reference harmonic coefficient** on that grid, approximately 0.163576 for power and 0.042591 for tide. The [sensitivity calculation](noise.py) applies the inverse to every independent input direction, sums absolute values across each output row and replays signs attaining the maximum. These are finite matrix norms estimated in floating point.

| Samples in time | Maximum gain for $f$ | Maximum gain for $\Delta G_{\rm wall}$ | $\epsilon$ for 10% wall error | $\epsilon$ for half the gas contrast |
|---:|---:|---:|---:|---:|
| 21 | 3.2812 | 0.0018963 | 0.001104 | 0.00006644 |
| 29 | 3.2810 | 0.0018977 | 0.001103 | 0.00006640 |
| 37 | 3.2806 | 0.0018982 | 0.001103 | 0.00006638 |

For example, the maximum recovered wall error at 37 nodes is about $0.0018982\epsilon$, compared with the reference-subtracted signal of $2.0934\times10^{-5}$ in maximum norm. The gas contrast is the distance between the two recovered wall histories at $\Gamma=3$ and $0$, about $2.5200\times10^{-7}$. Staying strictly below half that distance suffices for nearest-template classification if only those two exact alternatives are allowed. The allowed error is substantially smaller for that task. The local drive is much more sensitive to errors in power. A gain of 3.28 means even $\epsilon=10^{-6}$ permits a spurious drive larger than the example mimic.

These tests assume the correct clocks, geometry, launch profile, harmonic projection and equations. They omit fitting errors, unsampled variations, access to the source and detector noise models. The error budgets are conditional numerical examples and are unsuitable as observational thresholds.
