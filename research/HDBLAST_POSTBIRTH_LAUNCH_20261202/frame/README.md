# How much particle energy can one isotropic gas account for?

A gas can be hot and also move past an observer. Here we allow one component to have any energy spectrum and any collective velocity. In its own rest frame it must have the same pressure in all directions. We seek a lower bound on the fraction of the total particle energy that a second, freely distributed population would have to carry. The result is a necessary condition on stress moments. Several distinct distributions can have identical moments. Verifying thermal equilibrium also requires information about the distribution and the interactions that maintain it. A recent example in an expanding relativistic gas shows how closely the pressures can agree even when the angular and energy spectra differ. [de Brito and Denicol, 2026 preprint, sections 3.1–3.2](https://arxiv.org/abs/2611.27332)

## Energy frame and ensemble

Use units with light speed and particle mass equal to one. The solver records $p^\mu=(\gamma,\boldsymbol p)$ for each particle in the orthonormal shell frame. Its kinetic stress tensor is proportional to $\sum p^\mu p^\nu/\gamma$. Positive and negative charges have equal rest mass and equal simulation weights. Combine their tensors using their endpoint counts. The common density factor cancels from every fraction below. A particle's rest energy is included.

The future-directed timelike eigenvector of $T^{\mu\nu}g_{\nu\alpha}$ gives the velocity of the Landau frame, the frame in which the particle energy flux vanishes. There let $e$ be the energy density and let $m\leq P_2\leq M$ denote the three principal pressures. Here $m$ denotes the smallest pressure only. Define $s=m+P_2+M$ and $d=s-3m$. The kinetic tensor satisfies $0\leq s\leq e$. The calculation boosts the original tensor, checks the vanishing energy flux, and independently compares the resulting pressures to the eigenvalues of the mixed tensor. [Calculation](measure.py)

## Bound with arbitrary bulk motion

Consider decompositions of the measured stress tensor into two physically admissible kinetic tensors. Suppose the isotropic component has rest pressure $p$, speed $v$ in the total Landau frame, and energy flux of magnitude $q$ in direction $\boldsymbol n$. The rest of the particles have nonnegative distribution, energy $r$, opposite energy flux, and a positive semidefinite stress $P_R$ in that frame. The spatial stress of the moving isotropic component is $pI+qv\,\boldsymbol n\boldsymbol n^T$, so $p\leq m$. The perfect-fluid boost relations give $q^2=(qv)(e-r+p)$. With $q=0$ the formulas apply by continuity.

Cauchy–Schwarz on the residual particle distribution gives $q^2\leq r\,\boldsymbol n^TP_R\boldsymbol n$. The measured stress implies $\boldsymbol n^TP_R\boldsymbol n\leq M-p-qv$. Together these inequalities give $(qv)(e+p)\leq r(M-p)$. Since $\mathrm{tr}(P_R)\leq r$, the trace equation gives

$$
r\geq \frac{(s-3p)(e+p)}{e+M}.
$$

The numerator decreases on $0\leq p\leq m$ because $s\leq e$. Every such decomposition therefore satisfies

$$
\boxed{\displaystyle \frac{r}{e}\geq\frac{(s-3m)(e+m)}{e(e+M)}.}
$$

If the isotropic component shares the total energy frame, its pressure has no velocity-dependent term and $r/e\geq d/e$. Fractions refer to a single isotropic component of the selected particle sample. Two oppositely moving cold components can exhibit large combined pressure anisotropy. A lower bound does not assign any of the remaining particles a temperature.

An equality example tests the sharpness of the arbitrary-velocity bound in the class allowing massless residuals. Take $e=1$ and principal pressures $(0.08,0.19,0.51)$. One isotropic gas with proper energy $1-d$ and pressure $m$ moves along the largest-pressure axis. Give it $qv=d-r$, where $r=d(1+m)/(1+M)$. The residual consists of two equal-energy lightlike streams with equal longitudinal momenta opposing the gas and opposite transverse momenta. The code constructs both components, adds them, and recovers the original diagonal tensor. The bound then exactly equals the known residual energy fraction 0.386225. The null-stream example tests the inequality. The simulated charged particles have positive rest mass.

The implementation uses 45-decimal-digit arithmetic for the Lorentz transformation of the supplied numerical stresses. The extra precision limits cancellation for individual streams moving very close to light speed. Binary64 particle integration and finite sampling still determine the accuracy of the inputs. It also checks a boosted isotropic tensor, equal opposite beams with a known bound, and 100 mixtures with an explicitly constructed moving isotropic component and positive residual. The inequalities apply to nonnegative kinetic distributions. Subtracted stresses, field stresses, and overlapping components that double-count particles would require separate arguments. Numerical sample size, collision seeds and the parent integration each affect an inference about the underlying simulated distribution. [Checks and endpoint results](results.json)

The optional expansion comparison interpolates the recorded local kinetic density and proper age at radius increases of 10%, 15%, and 20% relative to each history's own first birth. Interpolation uses adjacent samples of the monotonically increasing radius. It provides a second way to align these finite histories.
