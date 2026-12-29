# A pair that survives extra harmonics

[Study](README.md) · [Calculation](higher.py) · [Bounds](higher.csv) · [Projected inputs](weights.csv) · [Free moments](moments.csv)

Can a cascade to higher frequencies remove the obstruction? Consider a single real massless conformal scalar on the unit three-sphere. Append any number of complete higher harmonic levels, initially in their free vacuum, to the recorded state. This **changes the scattering problem only**. Preparing a state with all these levels active during launch could give different weights.

## A conserved probability with a four-mode readout

Level $n$ has frequency $n$, harmonic degree $n-1$ and multiplicity $n^2$. Take

$$
 N=\sum_n t_n,\qquad E=\sum_n n t_n,\qquad D=E-N.
$$

Assume the state remains an angular singlet and the joint distribution of $N,E$ is conserved. The time dependence and strength of mixing within those subspaces are unrestricted. These assumptions hold for the resonant, normally ordered quartic vertex at any finite harmonic cutoff. A resonant $1\to3$ process would require the incoming harmonic's degree to exceed the sum of the three outgoing degrees by two. The angular integral then vanishes by harmonic orthogonality. The remaining resonant terms conserve particle number. Each fixed-energy block is unchanged by adding harmonics above its energy. This gives the same bounds for the direct sum over all energies.

At $D=2$, the only partitions are two level-two particles or one level-three particle, apart from spectators in level one. The latter partition carries angular momentum. The former contains just one singlet, the [radial pair](obstruction.md) $|s\rangle$. Let $Q$ project onto the singlets at $D=2$ and $N\le60$. Then

$$
 Q \le |s\rangle\langle s|\otimes I_{\rm rest},\qquad
 p_s\ge\langle Q\rangle=w=\sum_{N\le60}p_{N,N+2}.
$$

This projection detects exactly one specific superposition with two particles in the four level-two modes. It imposes no measurement on other levels. For a free Gibbs component with common level-two geometric ratio $q$, $p_s=q^2(1-q)^4\le16/729$, maximized at $q=1/3$. The bound survives arbitrary mixtures over temperature and chemical potential. For a coherent state $p_s\le e^{-\lambda}\lambda^2/8$ at total level-two intensity $\lambda$, giving $p_s\le e^{-2}/2$ also for any positive mixture of coherent states.

**A necessary amount of change.** To agree exactly with a free thermal mixture on level two, a more general process must decrease $\langle Q\rangle$ by at least $w-16/729$. To come within trace distance $\epsilon$, subtract $\epsilon$ from that requirement. This measures a loss of sector population. It does not specify a microscopic rate or an amount of energy transferred. Redistribution within the protected sectors cannot pay this cost. The estimate weakens by at most $\delta$ if the true prepared state is within trace distance $\delta$ of the assumed one.

## What remains of parity?

With higher levels, the $t_2$ count can become odd. For example, three degree-one harmonics can couple to a degree-three harmonic. Since $D$ is even in the input, odd $t_2$ requires a further odd harmonic degree $\ell\ge3$. To make a singlet, the other degrees must sum to at least $\ell$, giving $D\ge6$. At $N=2$ singlets always use equal degrees. Thus $P_{\rm odd}(t_2)\le1-h$ for $h$ the retained probability with $D\le4$ **or** $N\le2$. This is the **even** column. Using the same measurement as in the [three-level calculation](obstruction.md), the trace distance is also at least

$$
 \frac{w-C(1-h)}{1+C},
 \qquad C_{\rm thermal}=1024/19683,\qquad C_{\rm coherent}=5/32 .
$$

Take the larger of this expression and the direct pair gap in each column below. Bounds are rounded down on the decimal inputs. They hold at all times in the stated class.

| Full grid | Pair weight $w$ at least | Trace distance from thermal mixtures | Trace distance from coherent mixtures |
|---|---:|---:|---:|
| Centered | 0.11878 | 0.10179 | 0.07235 |
| Offset | 0.07185 | 0.04991 | 0.00419 |
| Switch alone | 0.09789 | 0.07595 | 0.03564 |

The offset result has the smallest margin. The control violates the same tests, which prevents interpreting this as a unique signature of a blast. The readout requires access to a complete set of four harmonics. A thermal ensemble conditioned on exact charges need not have a free Gibbs marginal. The [inversion test](obstruction.md) still applies to the nonnegative-temperature singlet comparison because at $N=2$ the two degrees must match even with the higher tower. Equilibration of other observables remains possible.

## Competition when the interaction is local

Now drop the resonance approximation and use the [weak time-dependent vertex](local.md) with a finite regulator. Resolve initial and final $E,N$. The [higher harmonic channels](extension.md) add two terms to the leading coefficient for an odd lowest-mode count at unchanged $E,N$. With $x=t_1,t=t_2,z=t_3$, define

$$
 X=(x+1)tz,\qquad Y=2(x+1)z(z-2)/11,\qquad
 J=(3x+t+z)^2(t+2)(t+4)/4.
$$

For a cutoff at least five, the inclusive coefficient is $R+\langle X+Y\rangle$, with $R$ from [the earlier correlations](../HDBLAST_PROBE_20261229/correlations.csv). The new **X,Y** denote polynomials, distinct from the level means in that file. Higher initial modes are empty. The single competing radial outcome at $\Delta(E,N)=(4,2)$ with no higher particles still has coefficient at least $\cos^2(0.72)\langle J\rangle$ for a nonnegative pulse lasting at most 0.36 in conformal time. All quantities are coefficients at vanishing area. They cannot be evaluated as probabilities at area 0.15 by simply multiplying by the area squared.

| Full grid | $R+\langle X+Y\rangle$ | Competing coefficient divided by this, at least |
|---|---:|---:|
| Centered | 43.871 | 12.82 |
| Offset | 254.987 | 12.72 |
| Switch alone | 164.056 | 12.70 |

The ratio exceeds 12.66 in every recorded case. This calculation compares specified final outcomes. It does not sum all nonresonant emission or remove the ultraviolet regulator. The global shape and sign restriction on the switch and the initial sector measurement matter. For a coherent unmeasured initial state the channel separation by energy transfer need not apply.

## Moment checks

[Number matrices](moments.py) give $\langle X\rangle,\langle Y\rangle,\langle J\rangle$ without a free particle-number cutoff for the finite prepared wavefunctions. In each reference radial basis the physical number is tridiagonal. Pad it by three rows and columns before diagonalization. Each polynomial has degree at most four in a single count, so any path that leaves the padded range cannot return in four steps. The auxiliary eigenvalues are quadrature nodes and need not be integers. Compare projected matrix powers up to four against generalized Laguerre overlaps through radial index 179 at relative spectral-norm tolerance $2\times10^{-10}$. Also reproduce the earlier forward and inverse exchange coefficients and compare to the nonnegative sums through $N=60$. The latter appear as **X60,Y60,J60**.

The arithmetic check uses rational inputs, a degree-ten cosine lower polynomial and a positive partial sum for $e^2$. Projection, launch, model and numerical errors lie outside the rounding bounds. All limits here apply to the stated matter sector. They give no observational evidence of a higher dimension.
