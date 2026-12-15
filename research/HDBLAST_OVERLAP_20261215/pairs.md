# What if the incoming particles retain their pair phase?

[Study guide](README.md) · [Expansion proof](expansion.md) · [Counterexample to the original jump inequality](vertex.md) · [Calculation](pairs.py) · [Independent check](pairs_check.py) · [Table](pairs.csv)

**The delay survives even when interference at production can return energy to the field.** Consider the narrower grids in the expansion study. Allow arbitrary physically admissible incoming pair correlations, with no assumption that the phases average out at crossing. At spread $10^{-4}$ and resolution cap $B=1$, the earlier argument without incoming pair coherence excludes 99% visibility through 117. The following, more conservative argument excludes it through 105. That difference is a cost of using weaker inequalities. It does not measure an advance in the time of heating.

| Spread | $B=0$ | $B=0.1$ | $B=1$ | $B=4$ | $B=16$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-4}$ | 111 | 111 | 105 | 93 | 72 |
| $10^{-5}$ | 217 | 216 | 206 | 184 | 144 |
| $10^{-6}$ | 407 | 405 | 388 | 348 | 276 |
| $10^{-8}$ | 1,957 | 1,932 | 1,758 | 1,471 | 1,034 |
| $10^{-10}$ | 42,178 | 41,625 | 37,351 | 28,504 | 16,202 |
| $10^{-12}$ | 908,715 | 896,798 | 804,712 | 614,110 | 349,082 |

For $B=0$ with a survival rotation that preserves the projected subspace, [a complementary estimate](coherent.md) recovers the nine original exclusions even with arbitrary incoming pair correlations. The table above permits more general survival rotations.

## Change the production law and its energy balance together

Keep §§1–3 of [the expansion model](expansion.md) except for the jump map and the field source. Use $\Delta\le10^{-4}$ and $0\le B\le16$. In each charge and helicity sector the incoming operator column consists of annihilators and the creators of partner modes. Let the incoming covariance be
$$
 0\preceq\mathcal F=
 \begin{pmatrix}F&C\\ C^\dagger&I-\bar F^T\end{pmatrix}\preceq I .
$$
The upper row of a canonical jump is $(\sqrt{1-s}\,U,\sqrt s\,V)$ with $U,V$ unitary, arbitrary compatible phases, and the common $s$ of §1. No alignment between the two flavour spaces is needed. The sector average pairs each incoming trace with an equally weighted partner trace as in [the vertex study](vertex.md). With $T=\langle\mathrm{tr}F\rangle$, $d=\langle\mathrm{tr}(QF)\rangle$, and $\delta T=T^+-T^-$, the actual jump obeys
$$
 \frac{\delta T}{N}=s(1-2T^-/N)+
 2\sqrt{s(1-s)}\,\frac{\mathrm{Re}\langle\mathrm{tr}(UCV^\dagger)\rangle}{N},
 \qquad J'=-\frac{\kappa^3a^3}{\beta}\,\frac{\delta T}{N}.
$$
A prime denotes a derivative with respect to $\log a$. At crossing the common physical energy per particle is $1/2$ in mass units. Thus $\delta T\,dC_{\rm shell}=-2\,dJ$ with the shell measure from §1. Using only the old occupation source for $J$ while retaining the interference in the particles would violate this balance. We still assume the common kinetic stress and conservation between jumps. For the local rate model we require the stated equation for the normal block and positivity of the joint covariance at crossing. No specific law for $C$ is required. The microscopic vertex option uses $B=0$ and the endpoint correction in [the connection estimate](connection.md).

The jump can have either sign. Nevertheless $|\delta T|\le N$ gives the same maximal field depletion used for $q\ge58/a^2$ after 10. The outgoing bright space holds at most three units, so
$$
 d^+\ge T^+-3\ge\delta T-3.
$$
This loses three units per crossed shell. It requires no signed proportionality between production and the outgoing projected count.

## Bounding the interference

Only the early shells $1\le y\le16$ are needed. The pre-crossing estimate of §6 uses only the evolution before the jump in each shell and the universal expansion bounds. It gives
$$
 d^-\le c+\frac{k\rho\mu^2\Delta\,256}{\kappa gq_i}<0.643,
 \qquad T^-/N\le(3+d^-)/N<0.025.
$$
From $\mathcal F^2\preceq\mathcal F$, $CC^\dagger\preceq F-F^2\preceq I/4$. Let $\|\cdot\|_*$ be the trace norm. In each sector the bright contribution $\|PC\|_*$ is at most $3/2$ by rank and operator norm. The rest satisfies $\|QC\|_*^2\le N\,\mathrm{tr}(QCC^\dagger)\le N\,\mathrm{tr}(QF)$. Average and use concavity of the square root. Thus
$$
 \frac{\langle\|C\|_*\rangle}{N}\le \frac{3}{320}+\sqrt{d^-/160}<0.074,
 \qquad
 \frac{\delta T}{N}\ge0.95s-0.074 .
$$
The last step uses $2\sqrt{s(1-s)}\le1$. Charging all incoming occupation at the worst dark-state rate would lose much of this margin.

## A field bound without assuming monotone decay

Set $t=a^{3/2}$ so $-dJ/dt=2\kappa^3 t\,\delta T/(3\beta N)$. Build a piecewise linear upper barrier from $b_0=400$ in steps $h=1/16$ to $t=64$. On a step starting at $t_i$ form
$$
 L_i=\frac{2(t_i+h)h}{3\cdot1.477},\qquad
 z_i=\frac{1.477(b_i-L_i)}{20(t_i+h)},\qquad
 s_i=1-\left(\sum_{j=0}^6 z_i^j/j!\right)^{-1},
$$
$$
 m_i=\frac{2(0.99979)^3t_i}{3\cdot1.478}(0.95s_i-0.074).
$$
The code checks $z_i>0$ and $0<m_i h<L_i$ on every step. At or above the line $b_i-m_i(t-t_i)$ the field would satisfy $J\ge b_i-L_i$. Since $q\le20/a^{3/2}$, this implies $s\ge s_i$, hence $-dJ/dt\ge m_i$. The positive part of the excess over the line cannot grow. At step end round the line upward to the next multiple of $10^{-6}$. All 1,008 steps in rational arithmetic yield $J(16)\le149.530045<152$. This argument permits an increase of the field below the line.

## Excluding a crossing

Use §5 with the new jump inequality. At a possible crossing through 16 the projected count would exceed
$$
 2(399-4)-(3+c)V_{16}-0.0049\,k\Delta\,\mathcal R_{G_{16}}(16)>752 ,
$$
contradicting the necessary count below 400. For all later times the early shells supply more than $2(399-152)-(3+c)V_{16}>456$ before subtracting dispersion losses. In §§6–7 use 456 in place of 576. Since $456^3>9737^2$, the feedback test now uses $1737^2$ in place of $5824^2$. The code also checks both momentum and mass tests and the first integer beyond each combined exclusion.

The calculation bounds every compatible incoming phase within this single-crossing model. It leaves open the production probability itself, the validity of the stress prescription in a coherent field theory, and models with repeated crossings, significant interaction energy or other independent couplings. It gives no temperature or time of thermalization.
