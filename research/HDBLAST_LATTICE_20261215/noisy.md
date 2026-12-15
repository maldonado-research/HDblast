# Two independently randomized memories

[Study](README.md) · [Single-bond dimer](dimer.md) · [Sparse density-matrix calculation](noisy.py)

In the two-site model at pulse duration $T=9.7$ and hopping $J=0.005$, scattering **reduces** the daughter energy for memory B at reset rate $0.1$ but **increases** it at rate $1$. For A the effect is positive at both rates. The rate is per site per unit time.

## Dynamics and energy accounting

Retain the [dimer](dimer.md) Hamiltonian, preparation and observables. Independently at each site $x$, redraw only its memory in the maximally mixed state at Poisson rate $r$. This erases correlations of that memory with the rest of the system. In the pulse, dropping the constant rest energy,

$$
\dot\rho=-i[JK+V,\rho]+r\sum_{x=0}^1(\mathcal P_x\rho-\rho),
\qquad
\mathcal P_x\rho=\tfrac{I_x}{2}\otimes\operatorname{Tr}_{x,\rm memory}\rho
=\tfrac14\sum_{p\in\{I,X,Y,Z\}}p_x\rho p_x^\dagger .
$$

Here $I,X,Y,Z$ are the identity and three Pauli matrices on the selected memory, and the tensor factors in the partial-trace expression are returned to their original order. Consequently $rT$ is the expected number of redraws at each site, including the identity in the Pauli representation.

The reset commutes with the parity and complex conjugation symmetry of the dimer. It preserves all memory-independent observables instantaneously. Write $V=V_{\rm conv}+V_{\rm sc}$ for conversion and scattering. Only $V_{\rm conv}$ contains a traceless memory factor, one per local term. Thus the total reset contribution to mean energy per unit time is $-r\langle V_{\rm conv}\rangle$. This vanishes by the same symmetry as $\langle V\rangle$ and $\langle K\rangle$. The mean switching work vanishes as well. This accounting covers the specified system. It places no bound on the resource cost of implementing an external reset apparatus.

## Numerical check

Each entry is a final mean divided by initial donor energy 8. Gain is the scattering-on value minus the scattering-off value. The last column uses the independent single-site solution at $J=0$, where the two sites factorize.

| Memory | $r$ | Off | On | Gain at $J=0.005$ | Gain at $J=0$ |
|:---|---:|---:|---:|---:|---:|
| A | 0.1 | .34649345 | .69170071 | +.34520726 | +.34523985 |
| B | 0.1 | .67153122 | .39112596 | −.28040526 | −.28052817 |
| A | 1 | .49991964 | .60258384 | +.10266420 | +.10265705 |
| B | 1 | .49996139 | .59449489 | +.09453351 | +.09452384 |

At nonzero hopping the [local charge displacement probability](dimer.md) at site 0 ranges from $0.00018318$ to $0.00061058$ across the eight evaluations. The two sampled rates indicate a sign change for B. They cannot establish a unique crossing or give a physical reset rate.

Run `python3 -I -B noisy.py` with NumPy, SciPy and [dimer.py](dimer.py) in the same directory. The code evolves all $276^2=76{,}176$ density entries at nonzero hopping. A local memory rotation brings the two conversion matrices to $Z$ and $sZ+\sqrt{1-s^2}X$. Multiplication of the odd parity basis states by $i$ then makes the coherent amplitude generator real and antisymmetric. In this basis each reset projects onto matching row and column bits of the selected memory and averages their two common values. A complex probe checks both superoperators against direct Hamiltonian multiplication and all Pauli conjugations in the original basis.

At zero hopping, fixing the original local flavor charges leaves 100 states. The dimer results are checked against a separate dense complex exponential on a single site's 100 density entries. The script also checks trace, Hermiticity, positivity, mean hopping, mean switching work, reset power at the end of the pulse and energy balance with absolute tolerance $10^{-11}$. These are floating-point tests for two sites and one bond.
