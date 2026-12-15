# Too few particles overall, too many in the softest modes

[Study guide](README.md) · [Classical source](spectrum.md) · [Exact tests](pauli.py) · [Numerical check](pauli_check.py)

The expanding example has too few processed particles for chemical equilibrium. Does that mean the entire gas is dilute? **No.** The particles still waiting for their first collision can overfill a small set of low-momentum states. A single distribution summed over all species can hide the conflict.

Assume one lepton and one Higgs particle per emission, with 12 massless lepton states (three left-handed doublets and their antiparticles) and four Higgs states. Treat the unprocessed particles as an additive, positive population of on-shell quasiparticles. Keep isotropic parent directions and the same classical, species-independent first-collision law for all unordered pairs as in [the moving-source study](spectrum.md). This is a test of an assignment to that classical model. It differs from the distinct-partner constant cross section in [the rate calibration](collisions.md).

At $n=\log a=0.0008$ throughout the comoving momentum interval $0.0000501\le k\le0.0000502$, either

* the lepton population exceeds its Pauli capacity, or
* the mean occupancy per Higgs state exceeds **6.42**.

This alternative applies to **any** assignment preserving the same total unprocessed spectrum with only these two species groups. Large boson occupation is allowed. It removes the small-occupation justification for dropping Bose factors in reactions involving these modes. A narrow band alone cannot establish a large effect on integrated energy transfer.

## 1. Phase space and arrival times

Let $K_\rho=\rho_0/m^4=160\beta/(8\pi^2)$ and $k=a|\mathbf p|/m$. For $d$ internal states define their mean occupation $\bar f$ by
$$
 \frac{d\nu}{dk}=\frac{d\,k^2}{2\pi^2K_\rho}\bar f(k).
$$
This follows from $d^3p/(2\pi)^3$ per state and the comoving normalization in [the particle test](count.md). A fermionic one-particle density has eigenvalues at most one. Its mean over directions and states cannot exceed one, even with uneven flavor populations. A mean below one by itself does not ensure that every eigenvalue is allowed.

Write $L=(1-\sqrt{0.9996})/4$, $R=1/2-L$, $W=R-L$. Let $f_0$ denote the lepton mean when the lepton is equally likely to receive either momentum of the emitted pair. The marginal is uniform on the moving band. At an observation time $t$ in e-folds, in the common support $e^t L\le k\le R$, the entire birth history contributes,
$$
 f_0(t,k)=\frac{40\beta}{12 k^2}\frac{4 C}{W}
 \int_0^t u e^{-2u}\exp[-(Z(t)-Z(u))/k]\,du.
$$
Here $4Cu e^{-u}$ counts pairs, $1/(e^u W)$ is the momentum density of one daughter, and $Z$ is the common optical variable. Outside the common support include only allowed birth times.

Dropping all losses and bounding $k$ below by $L$ gives $f_0\le (40\beta/12)2Ct^2/(WL^2)<0.999$ for $t\le0.000437$ at all momenta. The opposite inequality follows shortly afterward.

## 2. A lower bound independent of the numerical solver

The [optical equation](spectrum.md) gives $Z'(u)\le 4K_{\max}C u^2\log(R/L)/W$ by omitting all attenuation. On the full interval $0\le t\le0.01$ the collision coefficient is below $K_{\max}=7460000$, $W>0.49989$ and $\log(R/L)<9.2104$. Therefore
$$
 Z(t)-Z(u)\le A(t^3-u^3),\qquad
 A=\frac{4 K_{\max} C\,9.2104}{3\cdot0.49989}.
$$
Use $e^{-2u}\ge1-2t$. With normalized weight $2u/t^2$ the average of $t^3-u^3$ is $3t^3/5$. Convexity of the exponential and $W<1/2$ give
$$
 f_0(t,k)\ge\frac{40\beta}{12}\,4Ct^2(1-2t)\frac{e^{-b/k}}{k^2},\qquad b=3At^3/5.
$$
This lower bound decreases with $k$ wherever $b/k<2$. [Rational arithmetic](pauli.py) checks the support, monotonicity and the seventh-order lower Taylor polynomial at the right endpoint of each band.

| $t$ | Lower $k$ | Upper $k$ | Uniform lower bound on $f_0$ |
|---:|---:|---:|---:|
| 0.00048 | 0.00005005 | 0.0000501 | 1.019 |
| 0.0008 | 0.0000501 | 0.000054 | 1.43 |
| 0.0008 | 0.0000501 | 0.0000502 | 1.57 |

Thus the classical isotropic lepton assignment fails already by $t=0.00048$. For comparison, [numerical integration](pauli_check.py) gives a unit crossing at $k=0.0000501$ near $t=0.0004718134$ and $f_0\simeq1.7540$ there at $t=0.0008$. This is a fixed-momentum check. It does not date the onset of a physical process.

## 3. A change invisible to the total spectrum

At birth write $s=(ke^{-u}-L)/W$ for the lepton. Its partner has coordinate $1-s$. Consider the normalized lepton law
$$
 p_\alpha(s)=1+\alpha(2s-1),\qquad 0\le s\le1,\quad 0\le\alpha\le1.
$$
This is a kinematic example of a directional bias in the parent rest frame relative to the boost. It requires a preferred axis in that frame. We do not derive it from the spin or branching ratios of an HDblast parent. The parent ensemble can still be isotropic in space.

Since $p_\alpha(s)+p_\alpha(1-s)=2$, the unordered pair spectrum and **every species-summed first-collision result** are unchanged under the assumed common loss. If $f_L$ and $f_H$ are the new lepton and Higgs means, respectively, then
$$
 12 f_L+4 f_H=24 f_0 .
$$
The last row of the table now gives $f_H=3(2f_0-f_L)>6.42$ whenever $f_L\le1$. Moreover $f_L\ge(1-\alpha)f_0$, so even $\alpha=0.36$ is insufficient on this band.

At $\alpha=1$ the lepton weight is $2s\le 2(k-L)/W$ at allowed births. Dropping losses and maximizing $(k-L)/k^2\le1/(4L)$ gives, throughout $t\le0.01$,
$$
 f_L\le\frac{40\beta}{12}\frac{4Ct^2}{4LW^2}<0.0262 .
$$
The sum over lepton states is below 0.314. For an isotropic ensemble with an isotropic internal-state density this avoids the unprocessed lepton obstruction even if a single internal state carries that sum. It says nothing about the additional processed population. For $t=0.0008$ and $k=0.0000501$ the numerical Higgs mean for this forward assignment is about 10.52.

The next calculation should track species separately. Blocking, stimulated emission, inverse reactions, changed dispersion or removal rates can change the history that produced these bounds. The classical count and energy comparison remains a mathematical benchmark. Its aggregate agreement with a target would be insufficient to validate quantum kinetics.
