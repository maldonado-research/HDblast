# Numerical checks on the two repaired collision laws

The production table reproduced the continuous-energy scattering calculation within **3.27 parts per million** for the total and quadrupole cross sections at 123 tested pair energies. For the narrow forward cone with $\cos\theta>0.9999$, the largest relative error in its collision probability was **0.78 parts per million**. These are measured errors at the tested points. The probability bound used by the rejection sampler follows separately for every energy and angle in the tabulated model. [Numerical results](VALIDATION.json)

## Bound for every proposed encounter

Write $M=8300$ in daughter-mass units, $s=(p_1+p_2)^2$, $x=\sqrt{s}/M$, and $\beta=\sqrt{1-4/s}$. For opposite charges, the unpolarized production rate per unit angle cosine $z$ is $g^4\beta W(z)/(64\pi E_1 E_2)$ with $W=\tfrac14\|\mathcal M/g^2\|_F^2$. The repaired spin-one contribution to $\mathcal M/g^2$ is $x(d^1\circ C)$, where $d^1$ is the Wigner rotation matrix, the circle denotes entry-by-entry multiplication, and $C=48\pi\Delta a/(g^2\beta x)$. Every entry of $d^1$ has magnitude at most one. The interpolated $C$ is a convex combination of the two adjacent matrices, so its Frobenius norm is at most the largest node norm $B$ across both prescriptions.

Let $E(z)$ denote the previous bound for the Born differential rate and let $F=g^4\beta x^2B^2/(256\pi E_1E_2)$. The Frobenius Cauchy inequality bounds the new differential rate by $(1+\epsilon)E(z)+(1+1/\epsilon)F$ for each positive $\epsilon$. The second term is uniform in $z$. Its integral before the factor $1+1/\epsilon$ obeys

$$
2F \le \frac{g^4 B^2}{32\pi M^2}=G_{\Delta}.
$$

This follows from $s\le4 E_1E_2$ and $\beta\le1$. Choosing $\epsilon=\sqrt{G_\Delta/G_{\rm Born}}$ minimizes the combined global bound. The production code samples a mixture of the original envelope and a uniform angle with their respective integrated weights. Subsequent rejection uses the full corrected angular density. On the supported energy interval this samples the interpolated model exactly up to floating-point and random-number accuracy. The simulation separately checks its supported energy range.

## Independent comparison with continuous amplitudes

At each test energy, the reference projects the parent Dirac currents directly and diagonalizes the background phase and the Hermitian $K$ matrix. At the pole it takes the limit on the spin subspace orthogonal to the resonance. Near threshold it evaluates the differences in a form that retains the small correction when subtracting the identity. A logarithmic change of angular variable resolves the forward exchange peak. Repeating the reference with 16 and 32 angular nodes per bin and different partial-wave projection orders changed the moments by less than $4\times10^{-13}$ relative. [Reference calculation](resolved.py)

| Largest measured discrepancy | Coarse table, 1,481 nodes | Production table, 2,961 nodes |
|---|---:|---:|
| Differential density at test directions, relative | 19.37 ppm | 5.39 ppm |
| Total or quadrupole cross section, relative | 12.01 ppm | 3.27 ppm |
| Probability for $z>0.9999$, relative | 5.89 ppm | 0.78 ppm |
| Any of the eight bin probabilities, absolute | $6.95\times10^{-7}$ | $1.36\times10^{-7}$ |

The energy grid covers threshold to $256M$, with additional points across the resonance. Directions include both angular endpoints, closely spaced forward directions, and probes at fixed momentum transfer as the energy changes. The reference compares all nonzero densities on the tested points and two wall-frame boosts. The C++ interface rejects an energy beyond the upper table limit.

A separate test exercised 4,718,592 draws from the actual production envelope at nine energies and both prescriptions. It compared eight angular-bin counts, including the narrow forward cone, with the unconditioned probabilities from the direct reference. Rejected draws count in the denominator. The largest total-rate deviation was 1.09 binomial standard errors. The smallest unadjusted two-sided exact binomial p-value among the 144 angular-bin comparisons was 0.056. The two prescriptions share random draws at each test energy. [C++ adapter](adapter.cpp) · [Validation driver](verify.py)

To reproduce, provide the parent spin and repair study directory, header directories for the new envelope and coefficient model and the parent Born angular law, and coefficient tables generated with refinement levels one and two.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B verify.py \
  --parent "$parent_study" --envelope-dir "$envelope_dir" \
  --coefficient-dir "$coefficient_dir" --born-dir "$born_dir" \
  --coarse-table "$coarse_table" --production-table "$production_table" \
  --output /tmp/hdblast-dressed-validation.json
~~~
