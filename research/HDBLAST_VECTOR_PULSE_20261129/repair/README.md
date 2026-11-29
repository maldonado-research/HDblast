# How much does correcting the spin-one wave change scattering?

The additive resonance-plus-exchange model at width 0.035 fails a probability bound for an opposite-charge spin state just below the resonance. We replaced its full four-by-four elastic $J=1$ matrix with either of two exactly unitary matrices and reinserted the change into the angle-dependent scattering amplitude. At the energy of greatest real-part excess, the two prescriptions changed the **quadrupole transport cross section by −0.0332% and −1.3940%**. This cross section weights collisions by how effectively they redirect the pair's original axis in its center-of-mass frame. It differs from a pressure-change rate on a moving shell. [Probability check](../spin/README.md) · [Cross sections and checks](REPAIR.json)

| Pair energy $\sqrt{s}/M$ | Total change, phase product | Total change, additive $K$ | Quadrupole change, phase product | Quadrupole change, additive $K$ |
|---|---:|---:|---:|---:|
| 0.970000 | −0.0360% | −1.1696% | −0.0315% | −1.1673% |
| 0.982959 | −0.0381% | −1.3965% | −0.0332% | −1.3940% |
| 1.000000 | −0.0409% | −0.0205% | −0.0354% | −0.0177% |
| 1.017900 | −0.0440% | +1.4586% | −0.0379% | +1.4617% |

All changes compare with the uncorrected amplitude at the same energy. Both models use finite fermion masses, the original resonance position and the same real crossed exchange as the spin study. Other angular momenta use their original perturbative amplitudes. These choices impose elastic probability conservation on the problematic block. They do not fix an underlying microscopic theory or determine the cross section in the presence of open inelastic channels. The pulse simulation would have to be evolved again to measure how either prescription changes the plasma.

## The two prescriptions

Use $M=1$, $m=1/8300$, $\beta=\sqrt{1-4m^2/s}$, $y=w(s+2m^2)\beta$, and $d=(s-1)/y$. Let $P=vv^\dagger$ be the finite-mass rank-one projector onto the normalized pole spin state, and $B=B^\dagger$ the projected spacelike exchange in the same helicity basis. The earlier additive matrix is $a_{\rm old}=-P/(d+i)+B$. The isolated resonance has $S_s=I-2iP/(d+i)$.

* **Phase product.** Define $U=\exp(i\arctan B)$ by spectral calculus and set $S=U S_s U$. This preserves elastic unitarity and the symmetric spin matrix required by time reversal in this basis. For zero pole, $U^2=(I+iB)(I-iB)^{-1}$. For zero background this product returns $S_s$.
* **Additive $K$.** Put $K=B-P/d$, $S=(I+iK)(I-iK)^{-1}$. This Cayley transform is unitary for Hermitian $K$. For the singular point $d=0$, write $A=I-iB$ and evaluate the continuous expression $S=2[A^{-1} + A^{-1}vv^\dagger A^{-1}/(id-v^\dagger A^{-1}v)]-I$. Its denominator is nonzero because the Hermitian real part of $A^{-1}$ is positive definite. This prescription also returns the exact pole when $B=0$.

Both give $a=(S-I)/(2i)$ and agree at leading order in $g^2$ with the pole-plus-exchange Born amplitude at fixed energy away from the resonance. The replay checks zero-background and zero-pole limits, quadratic errors as the coupling parameter is halved and elastic unitarity at all eleven selected energies including $s=M^2$. The largest spectral-norm residual in $S^\dagger S-I$ was $4.3\times10^{-15}$ or smaller. [Code](repair.py)

## Restoring the angular dependence

With $z=\cos\theta$, $\lambda_i,\lambda_f$ the differences of physical helicities and $d^1$ the rotation matrix, replace only the partial wave that was changed:

$$
\mathcal M^{\rm new}_{fi}(z)=\mathcal M^{\rm old}_{fi}(z)+
\frac{48\pi}{\beta}d^1_{\lambda_i\lambda_f}(\theta)(a_{\rm new}-a_{\rm old})_{fi}.
$$

For distinguishable charges of equal mass, the differential cross section averaged over both incoming spins and summed over both outgoing spins is $d\sigma/dz=\sum_{fi}|\mathcal M_{fi}|^2/(128\pi s)$. Integrating this expression gives the total cross section. Weighting by $1-P_2(z)=3(1-z^2)/2$ gives the quadrupole transport cross section. The tabulated rates use units of $M^{-2}$. Wigner orthogonality gives a separate total-rate identity, $\Delta\sigma=12\pi(\|a_{\rm new}\|_F^2-\|a_{\rm old}\|_F^2)/(s\beta^2)$. Its largest residual relative to the original total was below $6\times10^{-16}$. Increasing the angular quadrature from 64 to 96 nodes changed the integrated rates by less than $5\times10^{-15}$ relative.

A second calculation obtained the unitary phase by polar decomposition and the $K$ result by real eigendecomposition, taking the orthogonal-subspace limit directly at the pole. It used the Clebsch–Gordan product of $d^1$ with $P_2$ and Wigner orthogonality to recover the quadrupole change from $J=1,2,3$ without integrating the modified angle-dependent cross section. Across all 44 changes, the difference between the two implementations was below $3.1\times10^{-15}$ of the corresponding original cross section. [Independent check](orthogonal.py) · [Comparison results](ORTHOGONAL.json)

Run the script from this directory in a checkout containing the sibling spin calculation.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B repair.py --output REPAIR.json
OPENBLAS_NUM_THREADS=1 python -I -B orthogonal.py --waves ../spin/waves.py --compare REPAIR.json --output ORTHOGONAL.json
~~~
