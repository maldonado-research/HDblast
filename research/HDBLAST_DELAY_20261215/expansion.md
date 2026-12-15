# How many pair directions does cosmological redshift open?

[Study guide](README.md) · [Matched pairs](../HDBLAST_SHARED_20261215/shell.md) · [Expanding Dirac benchmark](../HDBLAST_FEEDBACK_20261215/spin.md)

For one fixed parent momentum and helicity, consider all daughter modes whose summed comoving energy crosses the instantaneous parent energy during emission. In the moving benchmark below, their **combined** mean pair count divided by the donor filling is less than $1+9.64\times10^{-11}$. This holds even with arbitrarily many donor pulses and coupling to pairs outside that band. The total yield outside the band is a separate question.

## 1. From a local vertex to a direction

Use a flat Friedmann metric $ds^2=a^2(\eta)(d\eta^2-d\mathbf x^2)$, with proper time $d\tau=a\,d\eta$. In a periodic comoving volume $V$, take a massive Dirac donor $N$, a massless left-handed lepton $L$ and a massless conformally coupled scalar $\phi$. Use a spatially uniform coefficient $Y(\eta)$ multiplying the local Yukawa operator $\bar L N_R\phi^\dagger$ plus its adjoint. Rescale the spinors by $a^{3/2}$ and the scalar by $a$. The vertex factors cancel $a^4$ from the volume element. Both outgoing modes are then plane waves in conformal time.

Fix the comoving donor momentum $\mathbf q$. For scalar momentum $\mathbf k$, put $\mathbf p=\mathbf q-\mathbf k$, $k=|\mathbf k|$, $p=|\mathbf p|$ and $\Omega_{\mathbf k}=k+p$. Exclude zero modes. With spinors of unit one-particle norm, the interaction-picture coefficient for donor annihilation and pair creation is, up to a common sign,

$$
 g_{\mathbf k}(\eta)=Y(\eta)e^{i\Omega_{\mathbf k}\eta}
 \frac{\xi_-^\dagger(\widehat{\mathbf p})R(\eta)}{\sqrt{2kV}} .
$$

Here $\xi_-$ is a normalized negative-helicity lepton spinor and $R$ is the right-handed two-spinor of the freely evolving donor, including its phase. The volume integral enforces $\mathbf k+\mathbf p=\mathbf q$. Translating a source multiplies its Fourier component at fixed total momentum by one common phase. A localized source generally supplies many total momenta.

At rest $R=e^{-iM\tau}\zeta/\sqrt2$ for a positive-energy donor of mass $M$ and unit spinor $\zeta$. The squared angular factor $|\xi_-^\dagger(-\widehat{\mathbf k})\zeta|^2$ is $(1+\widehat{\mathbf k}\cdot\zeta^\dagger\boldsymbol\sigma\zeta)/2$. The frequency mismatch is $2k-aM$. Per unit proper time the coupling carries an extra $1/a$, consistent with $1/\sqrt{4(k/a)a^3V}$ at fixed comoving $k$. Physical volume alone does not determine the rotation angle.

At momentum $\mathbf q$ the rescaled Dirac Hamiltonian in the chiral basis has diagonal blocks $-\boldsymbol\sigma\cdot\mathbf q,+\boldsymbol\sigma\cdot\mathbf q$ and off-diagonal blocks $aM I$. Thus at nonzero $\mathbf q$, fixed helicity leaves $R$ proportional to a fixed spinor even when the solution mixes instantaneous positive and negative energies. The instantaneous direction is a fixed vector rotated by $e^{i\Omega\eta}$ up to a scalar. The parent phase affects transfer strength and detuning. It cancels from the direction projector. At a single degenerate $\Omega$, waiting and redshifting generate no new direction. For arbitrary donor spins the two columns of the spinor form factor suffice.

The matrix element follows from a local vertex. **Retaining only this conversion and its reverse is a model reduction.** It omits other terms in the field Hamiltonian and assumes a fixed total momentum, a finite regulated mode set, exact partner matching and no independent daughter scattering. Providing independent donors at the same momentum and spin requires additional labels or replenishment. Distinct parent momenta can share individual daughters, in which case their matched sectors cannot simply be added.

## 2. A bound inside any chosen band

Keep the continuous interaction in the interaction picture. Do not replace a long pulse by a single rotation of its integrated coefficient. On the matched subspace the composites are canonical fermions. The retained Hamiltonian is a passive one-particle mixing between donors and pairs. With empty pairs and independent donor fillings bounded by $f>0$, its full one-particle covariance divided by $f$ obeys $0\le X\le I$ at every time by unitary conjugation.

Choose a fixed band $S$ of labels with $\Omega\in[\Omega_-,\Omega_+]$ and projector $I_S$. Let $\Pi$ project onto the span of the allowed spin columns restricted to $S$, rotated by $e^{i\Omega\eta}$. Use one column for common fixed spin or helicity, both for arbitrary spins. Its rank $r$ is at most one or two respectively. Put $Q=I_S-\Pi$, extended by zero outside $S$. Even if donors couple simultaneously to modes outside $S$, every coupling column is annihilated by $Q$. Thus $\mathrm{Tr}(QX')=0$ by the covariance commutator equation.

Write $L=\mathrm{Tr}(QX)$ and $D=Q\Pi'\Pi=iQ\Omega\Pi$. Then $\Pi'=D+D^\dagger$ and

$$
 L'=-\mathrm{Tr}(\Pi' X),\qquad
 |L'|\le\|D\|_1,\qquad
 |L'|\le 2\|D\|_{\rm HS}\sqrt L .
$$

The first bound uses the positive and negative eigenvalues of $\Pi'$, the signed singular values of $D$. The second uses Cauchy–Schwarz and $\|QX\Pi\|_{\rm HS}^2\le\mathrm{Tr}(QX^2Q)\le L$. Integrate from $L(0)=0$, using $\sqrt{L+\epsilon}$ and then $\epsilon\downarrow0$ for the second estimate. Subtracting the midpoint of the frequency band from $\Omega$ leaves $D$ unchanged and bounds every singular value by $(\Omega_+-\Omega_-)/2$. For conformal duration $U$,

$$
 \boxed{\displaystyle
 \frac{\mathbb E m_S}{f}=\mathrm{Tr}(I_S X)
 \le r\,[1+\min(y,y^2)],\qquad
 y=\frac{\Omega_+-\Omega_-}{2}\,U,\qquad
 U=\int\frac{d\tau}{a(\tau)} .}
$$

For one column the singular speed is exactly the standard deviation of $\Omega$ in its normalized squared amplitudes. In particular a fixed comoving band has a finite bound even over infinite proper time if the remaining conformal time is finite.

## 3. How wide is the resonance sweep?

Use $a(\eta)=(1+10g\eta)^2$, $g=5.1\times10^{-7}$ from $a=1$ to $\log a=x=0.001$. Then $U=2(e^{x/2}-1)/(20g)<98.064$. Choose the band between the initial and final instantaneous positive parent eigenenergies $\sqrt{|\mathbf q|^2+a^2M^2}$.

| Donor | Upper bound on band width | Upper bound on $y^2$ |
|---|---:|---:|
| Rest, $M=0.5$ | $0.5(e^x-1)$ (exact width) | $0.000602$ |
| Moving, $M=0.01$, $\lvert\mathbf q\rvert=0.5\sqrt{0.9996}$ | $10^{-4}(e^{2x}-1)$ | $9.64\times10^{-11}$ |

For the second row rationalize the energy difference. The denominator is at least one. Both rows follow by using $e^z\le1+z+z^2/[2(1-z/3)]$ for $z=x/2,x,2x$ from the exponential series.

This band is a counting choice. A finite-time source can populate modes well outside it. The calculation gives no exact energy selection, plasma production rate or bound on the combined yield across overlapping parent momenta. The mean bound is per fixed momentum sector, independent of the number of angular labels and conditional on the stated reduction.
