# Can the shell start with a well-defined quantum current?

Ricardo Maldonado · 13 December 2026 · GitHub supplement to [Can interference erase the energy cost of an electric impulse?](https://doi.org/10.5281/zenodo.25142899)

**The initial accelerations have a limit for one explicit preparation of the charged field.** The construction keeps the two prescribed waves on a contracting shell. It selects a state that follows both the initial velocity and the initial acceleration of the local Dirac Hamiltonian. Those accelerations depend in turn on the state. We solve this feedback problem at contact.

In the [pair study](../HDBLAST_PAIR_SOURCE_20261213/README.md), each point used an independent homogeneous Dirac field with canonical momenta inside a ball of radius $K$. The initial state filled the instantaneous negative levels. That choice gives zero initial excitation energy at every finite radius. On a moving background it can also produce an artificial transient that persists as the radius grows. Here the mass already changes at contact because the shell contracts, even though the initial electric field vanishes.

## Three distinct results

**1. A diagnostic for prescribed histories.** For a fixed smooth history, the [energy](uv.md) has a logarithmic contribution from the observation time and, for an instantaneous start, one from the initial time. Subtracting both logarithms can leave a converging energy while the [mass response](current.md) still oscillates as the upper edge of the momentum integral moves. Testing the energy alone could give a false indication of convergence.

| Initial preparation | Large-momentum behavior on a fixed smooth history |
|---|---|
| Instantaneous negative levels | An initial logarithm can survive local subtraction. The sharp-cutoff mass response generally oscillates if the initial mass slope is nonzero. |
| First derivative correction | The initial logarithm disappears. The locally subtracted current converges for positive times, with possible nonuniform behavior near contact. |
| Two derivative corrections at high momenta | After local subtraction the energy and all four responses converge uniformly through contact. The limiting work identity holds from the initial time. |

**2. Self-consistency at contact.** The [two-term construction](contact.md) uses the first correction everywhere and the second for $|p|\ge10^6$. With the specified logarithmic subtraction and reference momentum one, the [contact map](contactlimit.md) is a contraction with constant below 0.037 for every $K\ge10^6$, including the limiting equations. For the same seed, incident history and gap convention, let $z_K$ collect the two wave accelerations $y'(0)$ and the derivative of the expansion rate $\dot H(0)$ in the chosen model units. The solution is unique in the stated box and satisfies
$$
 \|z_K-z_\infty\|_2<3\times10^{-20}/K.
$$
This is an absolute bound in the model normalization. It measures residual cutoff dependence at contact. It gives no estimate of systematic error from the choice of initial state or physical model.

**3. Evolution at finite cutoff.** With either the original prescription or the specified local subtraction, the [shell proof](logshell.md) permits any incoming covariance with initial excitation energy at most $10^{-28}$ in comoving units. The constructed state costs less than $3\times10^{-29}$ over the finite range tested. For either placement of the wave maxima at $K=10^8$, the absolute combined density stays below $8.3\times10^{-19}$ in shell units through $t=.002$. The scalar velocity remains above .118 from $s=300000$ to that time. The proof includes the mass derivative in gravity and allows the subtracted density to be negative.

## What the calculations leave open

The prescribed histories in the first result are held fixed when $K$ changes. In the coupled calculation the histories themselves depend on $K$. Convergence at contact and finite bounds through a positive time do not imply convergence of the subsequent evolution. The subtraction chosen here eventually makes the coefficient $1-Z$ in the finite wave equation vanish as $K$ rises far beyond the tested interval. A continuation past that regime would need a separate physical argument.

The local model omits fermion transport, magnetic forces on the spinors and the full spatial charge constraint. These finite parts have a reference-scale dependence. Establishing a covariantly renormalized stress tensor and a physical initial state requires further work. No observational or thermal history is inferred.

## Verification

The [weak mass ramp](uvexample.md) displays the persistent cutoff oscillation analytically. An [exact rotating Hamiltonian](rotation.md) tests all three preparations at 100 combinations of radius and time per preparation. The numerical tests check expansions in tractable cases. The general arguments and their assumptions are in the notes.

Use a checkout containing this directory and the adjacent **HDBLAST_PAIR_SOURCE_20261213** study. From this directory run

~~~sh
python -I -B verify.py
~~~

The [workflow](../../.github/workflows/initial-state.yml) uses Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The command verifies both manifests, checks the incident histories, repeats the earlier pair calculations and runs [finite shell](logshell.py), [graph](contact.py), [limiting map](contactlimit.py), [mass ramp](uvexample.py) and [rotating field](rotation.py) checks. Assertions must be enabled.

## Prior work

The relation between initial singularities and fermionic state preparation has an established literature. [Baacke, Heitmann and Pätzold](https://arxiv.org/abs/hep-ph/9806205) use a Bogoliubov transformation in a homogeneous scalar background. [Beltrán-Palau, Navarro-Salas and Pla](https://arxiv.org/abs/2001.08710) address adiabatic regularization of electric currents. A [2026 treatment of arbitrary electric polarization](https://arxiv.org/abs/2602.00873) includes the current and energy-momentum tensor together. The results here concern a particular canonical ball, a chosen state and contact equations in the HDblast model.

This AI-assisted supplement was developed after the linked archive. The archive contains the underlying study. The supplement is distributed separately on GitHub. Internal checks do not constitute external peer review. [Licensing](LICENSE).
