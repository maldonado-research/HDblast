# How much energy can the live Maxwell field put into ordinary matter?

At radius 120, a shell pulse governed by the inherited Maxwell flux and gravity equations cannot raise **all of the non-vacuum matter together** above $2.404\times10^{-8}$ times the stored potential, provided the potential stays fixed, the bulk mass stays nonnegative, and the combined matter pressure stays above $-b/3$ for non-vacuum density $b$. The bound allows matter to change species and exchange energy internally. Even starting around radius 3, the corresponding ceiling is **3.466%** of the potential. It therefore excludes radiation majority in these continuations. [Checkpoint data](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.json) · [Results for all four cases](results.json)

## An exact energy identity at the wall

Write $N=\ln(a/a_0)$, $H=\dot a/a$ and $u=aH$. A prime denotes differentiation with respect to $N$. All densities exclude wall tension. Assume a fixed vacuum component $V$ and define $b=\rho-V\ge0$ and $p_b=p+V$, where $\rho,p$ are the total wall density and pressure. For the measured radial Maxwell ansatz, $I,O$ are the two signed characteristic amplitudes, $X=I+O$ and $Z=I-O$. The wall flux is $J=I^2-O^2=XZ$, the normal pressure is $P_n=(X^2+Z^2-B^2)/2$, and the magnetic amplitude obeys $(a^2B)^{\cdot}=2aX$. The gravitational constraint, energy balance and mass flux are

$$
H^2=\rho(2+\rho)+\frac{\mu}{a^4}-\frac1{a^2},\quad
\dot\rho=2J-3H(\rho+p),\quad
\dot\mu=-4a^4[HP_n+(1+\rho)J].
$$

These are wall equations. The argument needs no assumed sign for $J$ or $P_n$ and no prescribed time history for the incident wave. [Wall equations and narrower component bound](../flux/)

Define $A=\mu/a^4+2(1+V)b+b^2=H^2+a^{-2}-V(2+V)$ and $L=A+B^2$. Direct differentiation cancels both terms proportional to $J$. Completing the square with $B'=-2B+2X/u$ gives

$$
L'=-\frac{4\mu}{a^4}-6(1+\rho)(b+p_b)
-2(1-u^{-2})B^2-2(X-B/u)^2-2Z^2 .
$$

For the broad pressure condition $p_b\ge-b/3$, the enthalpy term satisfies $6(1+\rho)(b+p_b)\ge4(1+V+b)b\ge2[2(1+V)b+b^2]$. If $\mu\ge0$, then $A\ge0$. The gravitational constraint implies $u^2\ge a^2V(2+V)-1$. All checkpoints have $C=a_0^2V(2+V)>2$, so a regular initially expanding continuation stays at $u>1$ under the stated assumptions. It follows that $L'\le-2(1-u^{-2})L$. Integration and quadratic inversion give

$$
L(N)\le L_0 e^{-2N}\left[1+\frac{1-e^{-2N}}{C-1}\right]=L_{\max}(N),
\qquad
b(N)\le\frac{L_{\max}(N)}{\sqrt{(1+V)^2+L_{\max}(N)}+1+V}.
$$

The right side decreases throughout the expanding interval. Free conversion among massive particles, massless products and internal kinetic energy is allowed as long as the total stress and density satisfy the assumptions. Isotropic gases of ordinary massive and massless particles satisfy $p_b\ge0$. A changing vacuum sector, an additional source whose energy and normal stress obey different junction conditions, a negative bulk mass, or significant angular dependence requires its own analysis. Any continuation must still solve its field equations. [Derivation checks and conversion example](check.py)

## Applying the bound to inherited expanding states

The table gives upper ceilings across the two preparations and both fine grids. The center and positive half-angle states reach all three checkpoints. Each bound is conditioned from its own start and applies throughout the continuation while the foregoing hypotheses hold. On the earlier checkpoints the saved output has only the radiation-like density, not the two Maxwell components separately. We reconstruct it by both $R=\rho-V-D-K$ and $R=3(p+V-K)$, using measured neutral dust $D$, kinetic density $K=\dot\phi^2/2$ and the plateau coupling $k=0.04$. The sheet energy $k(X^2+B^2)/2$ is no greater than $R$, which implies $B^2\le 2R/k$. At the final checkpoint we use the recorded $B$ directly. These are model arithmetic on numerically measured initial states. The matter assumptions for reconstructing the initial fields can be relaxed after the starting instant in the general bound.

| Starting radius | Ceiling on all non-vacuum energy divided by $V$ | Ceiling on radiation divided by $V$ when dust and free kinetic energy dilute separately |
|---|---:|---:|
| About 3 | 0.03466 | 0.03386 |
| About 6 | 0.002006 | 0.001899 |
| About 120 | $2.404\times10^{-8}$ | $1.063\times10^{-8}$ |

The last column evaluates the [separate-component identity](../flux/) with the same initial magnetic bounds. It requires $D\propto a^{-3}$ and $K\propto a^{-6}$ throughout. The general column allows processes that violate both dilution laws. In either column the unconverted potential enters the denominator.

## A check with matter changing into radiation

For an explicit ordinary-matter example, take the finest center endpoint's neutral density $D_0=1.4620\times10^{-9}$, radius and bulk mass. Choose zero initial radiation, other matter, and Maxwell field for this illustrative model. Convert dust to radiation at rate $2HD$ so $D'=-5D$ and $R'=-4R+2D$. Then $D=D_0e^{-5N}$, $R=2D_0e^{-4N}(1-e^{-N})$, and $p_b=R/3$. After one e-fold, radiation accounts for **77.46% of the non-vacuum matter** but only **$3.05\times10^{-10}$ of $V$**. An adaptive time integrator reproduced the analytic solution at 41 points. The calculation also verifies the energy identity on signed Maxwell states and checks the integrated envelope against independent quadrature. The measured HDblast states themselves did not perform this imposed dust conversion. [Code](check.py) · [Numerical values](results.json)
