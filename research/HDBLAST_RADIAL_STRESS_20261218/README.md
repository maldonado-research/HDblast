# Can an outward blast leave energy at rest?

Ricardo Maldonado · HDblast · 18 December 2026 · Theoretical note

An expanding spherical flash can have zero total vector momentum. Its opposite sides still run away from each other. Adding their energies in a common frame can overestimate what is available to matter at any one location.

**For an isolated outward pulse made entirely of radial massless particles, the particle model below forbids producing any massive particles or isotropic bath, even during expansion.** This statement assumes a prescribed spatially flat background, local stress conservation and no seed material. It admits arbitrarily strong collisions consistent with those assumptions. The obstruction is sharp. An outward scalar wave with identical initial energy and momentum can evade it immediately by developing negative pressure tangent to the wavefront. That change by itself produces no thermal bath.

## What can be tested

Start with a short outward radial flash of energy $F>0$ and cold matter of energy $M$ at rest. Count both on the same initial slice. The estimate uses all their energy, including the energy in any products that later escape. It bounds the integral $J$ of the local energy-current norms, defined precisely below. For a retained cold component at rest this counts its full rest energy. For general stressed matter the distinction between observers matters.

$$
 J\le \sqrt{M^2+2MF}.
$$

Consequently, under the particle assumptions, requiring a component at rest worth $M+qF$ for $0<q<1$ requires

$$
 \frac M F\ \ge\ \frac{q^2}{2(1-q)} .
$$

| Desired added energy as a fraction of the flash | Necessary initial cold mass divided by flash energy |
|---|---:|
| 50% | 0.25 |
| 90% | 4.05 |
| 99% | 49.005 |

These are necessary conditions. A cold seed can move after impact. Subtracting $M$ as the energy of a surviving seed requires that this energy is still counted in the proposed retained component. A pre-existing bath, inward beam, external agent, field tension, changing gravitational geometry or second injection requires its own balance.

* [Proof for expanding backgrounds](balance.md) derives the bound and a freely crossing example that reaches equality without thermalization.
* [Pressure and the scalar counterexample](pressure.md) bounds how fast the radial momentum can change. An outgoing scalar wave attains the initial rate. The same calculation gives a separate condition on a timelike test shell.
* [Reproduce the tests](#reproduce-the-tests) links an exact series calculation, a finite-grid wave calculation and algebra checks. No observations were fitted.

## Why this matters to HDblast

The [fixed-target collision study](https://doi.org/10.5281/zenodo.25395571) allows a fixed contact to take momentum. The present test removes any such external support. It also makes clear why counterpropagating beams striking the **same** patch can be more effective than an outward blast with opposite momenta in remote patches. The former can start with small signed radial momentum. The latter starts with radial momentum equal to the full pulse energy.

A model of a higher-dimensional blast must identify which stress or incident direction evades this restriction and calculate its magnitude. The [earlier gravitating shell balance](https://github.com/maldonado-research/HDblast/blob/d2254af8cbfe19e4e5fc0c0449f43aeb4a66d885/research/HDBLAST_BULK_CAUSAL_REACH_20261204/flux/README.md) has dynamical geometry, flux and normal pressure. It lies outside the theorem here. The natural next test is to evaluate the analogous radial balance in that metric, including the junction terms and the wall's initial tension. Counting a mirrored copy as a second independent energy supply would change the energy budget.

No dimension can be inferred from this result. The calculation works in other spatial dimensions with the corresponding number of tangent directions. There is no evidence here for the origin of the Big Bang. This is an AI-assisted derivation with internal checks. No claim of mathematical priority or independent peer review is made.

## Reproduce the tests

Use Python 3.12 with NumPy. The numerical wave replay uses floating point. The other two checks use the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B check.py
python3 -I -B series.py
python3 -I -B scalar.py
~~~

[Algebra and examples](check.py) · [Exact scalar expansion](series.md) · [Series code](series.py) · [Wave experiment](scalar.md) · [Wave code](scalar.py) · [License](LICENSE)

## Related work

The inputs are stress conservation, the radial multiplier $\nabla r$ and causal flux inequalities. [Andréasson](https://arxiv.org/abs/1106.1367) reviews relativistic kinetic matter. [Bazow et al.](https://arxiv.org/abs/1507.07834) solve a spatially homogeneous expanding Boltzmann model. Their isotropic preparation differs from the radial data here. [Takamizu and Maeda](https://arxiv.org/abs/hep-th/0406235) study particle production in a domain-wall collision with field stresses. [Shiromizu, Maeda and Sasaki](https://arxiv.org/abs/gr-qc/9910076) treat the gravitational brane equations with reflection symmetry. These references motivate the comparison. The inequalities below follow from the assumptions in the linked proofs.

This supplement follows the fixed-target study and is separate from that Zenodo edition.
