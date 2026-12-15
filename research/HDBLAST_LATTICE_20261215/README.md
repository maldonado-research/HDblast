# Does the energy reversal survive at finite particle density?

Ricardo Maldonado · HDblast · 15 December 2026 · [Proof and Hamiltonian](certificate.md) · [Large volumes](volume.md) · [Two sites](dimer.md) · [Two sites with noise](noisy.md) · [Zenodo](https://doi.org/10.5281/zenodo.25251113)

**Yes, in a lattice model with weak motion between cells.** We can increase the number of donors and the volume together. The sign still depends on how much information a local quantum memory retains about earlier conversions. The effect survives some loss of memory. At a higher reset rate both examples instead gain energy from scattering. In the limit of arbitrarily frequent resets at fixed duration, conversion itself is suppressed.

## The comparison

The [earlier coherent example](../HDBLAST_MEMORY_20261215/coherent.md) prepared two donors. Here we put two possible donor modes and a shared two-state memory in **each** cell of a regular lattice. Each mode starts occupied independently with probability $p$. Daughter modes start empty. Each donor can turn into a boson and a fermion. A fermion can move to a neighboring cell with hopping amplitude $J$. Two fermions can scatter into different species. All reactions allow the reverse process.

Changing the relative phase of the two conversion interactions changes how their orders interfere. A and B have identical elementary transition strengths. Each cell independently loses its memory at rate $r$. Compare scattering on minus off at the end of a square interaction of duration $T$, with conversion strength set to one. The measured quantity is **mean total daughter energy divided by initial mean donor energy**. Positive changes mean that more energy ends up in the daughter particles.

## Bounds that hold between the sampled times and reset rates

Take any even periodic side length of at least four, in one, two or three spatial dimensions. For every $9.6\le T\le9.8$, the following strict bounds on the change hold in **percentage points**. The limits of very large lattices obey the same bounds.

| Initial occupation and hopping | Resets per cell per time unit | Memory A | Memory B |
|---|---|---:|---:|
| $p=1$, $\lvert J\rvert\le0.005$ | 0 to 0.1 | above +24 | below −17 |
| Same | 0.75 to 1 | above +1 | above +1 |
| $0.75\le p\le1$, $\lvert J\rvert\le0.003$ | 0 to 0.1 | above +19 | below −14 |
| Same | 0.75 to 1 | above +2 | above +2 |

For B, at least one sign change must therefore occur between rates 0.1 and 0.75. These intervals were chosen after exploring the dynamics. They do not imply a unique crossing in reset rate or a generic sign at arbitrary times. The clock and energy units here differ from the [finite reservoir comparison](../HDBLAST_MEMORY_20261215/collisions.md).

At $T=9.7$ and $J=0.005$, a separate [two-site simulation](noisy.md) changes B's effect from **−28.04** points at $r=0.1$ to **+9.45** points at $r=1$. This is a small-system check with one bond. The volume-independent bounds come from controlling the effect of all bonds incident on a measured cell.

## Where the energy comes from

A symmetry forces the mean external work to vanish, even though fermions move and individual work measurements may fluctuate. The entire work distribution is symmetric even at fixed measured donor loss. The extra mean daughter energy comes from the donors. At fixed positive density and finite time the variances of the energy fractions fall at least as fast as the inverse number of cells. The [derivation](volume.md) includes the statistical variation of independent local memory rotations. A shared random pulse duration would need a separate analysis.

## What remains open

This construction tests one obstacle to extending a two-particle calculation to a macroscopic system. It uses a fixed lattice spacing, specially matched on-site energies, flat bands for three species, slow motion for one fermion species and externally imposed memory loss. The local two-state memories have no energy splitting. This limits what the model can say about realistic spectral broadening, thermalization and work. No continuum limit, expanding background, primordial source, radiation temperature or observation is derived. The ability to prepare donors remains an assumption of the wider HDblast hypothesis.

A useful next test is to replace the imposed resets by a finite-band environment with a specified correlation function. One should then measure the decay of phase information, follow any energy exchanged with that environment and test sensitivity to detuning of the donor energy. Only after a physical clock is specified would a comparison with the expansion rate have a direct interpretation.

## Verification

From this directory use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. No remote datasets are required.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

* [bounds.py](bounds.py) uses exact integers and fractions to enclose the one-cell means, then applies the [analytic estimates](certificate.md) to cover continuous parameter ranges and all specified lattice sizes.
* [independent.py](independent.py) uses a separate complex density generator in the original basis to check all 1,554 sampled contrasts and the corresponding 3,108 density matrices.
* [dimer.py](dimer.py) constructs the two-site fermion signs directly and checks the noiseless evolution. [noisy.py](noisy.py) evolves the density operator including independent resets at both sites.
* The [workflow](../../.github/workflows/lattice.yml) pins the test environment. The calculations are theoretical and AI-assisted. See [license](LICENSE).

## Related work

[Yu, Sun and Zhai](https://arxiv.org/abs/1708.08070) discuss dynamical symmetries in generalized Hubbard models. [Nachtergaele, Sims and Young](https://arxiv.org/abs/1705.08553) develop propagation bounds for lattice fermions. Here we give the symmetry and locality estimates for the specific conversion and scattering model. [Sriram, Pal and Santos](https://arxiv.org/abs/2609.01606) discuss why relaxation depends on preparation and observable in a different system. [Bhusal et al.](https://arxiv.org/abs/2512.16203) study fermion production in a particular inflaton model with a quartic minimum. That work illustrates the need for a dynamical source before drawing cosmological conclusions from fermion production.
