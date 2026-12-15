# Does the finite-time bound survive cosmological expansion?

[Study guide](README.md) · [Frozen pulse](window.md) · [Arithmetic and mode integration](spin.py)

**Yes, for a specified free Dirac parent and a single spin channel.** In this extension the parent mode evolves throughout the emission interval. The estimate on the mean inverse momentum per pair remains below 48.8% of the original energy-conserving value. The average free daughter energy per pair still exceeds 0.5159 in the same comoving units. This is a conditional production calculation. The full time-dependent plasma remains unresolved.

## 1. Which amplitude is being computed?

Use conformal time $u$ in units of the inverse field mass and comoving energies in units of that mass. Prescribe the spatially flat metric with scale factor $a(u)=(1+10gu)^2$, $g=5.1\times10^{-7}$, through $U=2(e^{0.001/2}-1)/(20g)$. Take a free massive Dirac parent $N$ with comoving momentum $Q=\sqrt{0.9996}/2$ along the positive third axis, mass $M=0.01$ and negative helicity. Select the initial positive-energy mode at $u=0$. Write $E=\sqrt{Q^2+M^2}=0.5$.

Use a massless left-handed lepton and a massless conformally coupled scalar. At first order in a weak Yukawa interaction $b(u)\bar\ell_L N_R H$ plus its Hermitian conjugate, retain the matrix element that annihilates the prepared parent and creates the two daughters. The real external envelope $b$ is nonzero, vanishes at the endpoints and has a square-integrable first derivative. These conditions ensure a finite second frequency moment. The spinors and scalar carry factors $a^{-3/2}$ and $a^{-1}$ respectively, cancelling $a^4$ at the vertex. The free outgoing modes have plane-wave dependence in conformal time.

In the left, right Weyl basis with the fixed spin-down two-spinor suppressed, the normalized parent amplitude obeys

$$
 i\partial_u\binom{L}{R}=
 \begin{pmatrix}Q&Ma\\ Ma&-Q\end{pmatrix}\binom{L}{R}.
$$

The lepton spin sum $rI-\boldsymbol\sigma\cdot\mathbf p$ projected onto spin down gives $r+p_z$ for lepton momentum $\mathbf p$ of magnitude $r$. Thus the [two-body reduction](window.md) holds with the complex envelope $B(u)=b(u)e^{iEu}R(u)$ replacing the real pulse in the normalized line. This follows by writing $bR e^{isu}=B e^{i(s-E)u}$ for total daughter energy $s$. The accepted part of the line is $s\ge Q$. Exact evenness of the line is no longer automatic.

## 2. Control the small right-handed component

Put $\omega=\sqrt{Q^2+M^2a^2}$, $\theta=\arctan(Ma/Q)$ and $\Phi(u)=\int_0^u\omega(v)dv$. Use the real rotation $O(\theta/2)$ whose first column is $(\cos(\theta/2),\sin(\theta/2))^T$. In the instantaneous basis write

$$
 \binom{L}{R}=O(\theta/2)
 \binom{e^{-i\Phi}z_+}{e^{i\Phi}z_-},\qquad
 z_+(0)=1,\quad z_-(0)=0 .
$$

Then $z_-'=-(\theta'/2)e^{-2i\Phi}z_+$ and $z_+'=(\theta'/2)e^{2i\Phi}z_-$. Norm conservation gives $|z_\pm|\le1$. Let $\eta(u)=(\theta(u)-\theta(0))/2$. Integrating first gives $|z_-|\le\eta$ and $|z_+-1|\le\eta^2/2$. On this interval $\eta\le M(a-1)/(2Q)<1.01\times10^{-5}$.

The small right-handed fraction calls for a sharper estimate. Integrate the $z_-$ equation by parts using $(e^{-2i\Phi})'=-2i\omega e^{-2i\Phi}$. Put

$$
 F=\frac{\theta'}{4\omega}=\frac{MQa'}{4\omega^3}.
$$

Here $a'\propto\sqrt a$, so $F$ increases because $Q^2>5M^2a^2$. The two endpoints plus the integral of $|F'|$ cost at most $2\max F$. The remaining term costs at most $\max F\int |z_+'|du\le\eta\max F$. Hence

$$
 |z_-|\le(2+\eta)\max F<2.1\times10^{-7}.
$$

Since $\sin(\theta/2)\ge\sqrt{(E-Q)/(2E)}>0.01$ and
$0\le\Phi-Eu\le UM^2(a(U)^2-1)/(2E)<0.000021$, we have the **pointwise** estimate

$$
 \frac{|e^{iEu}R(u)-\sin(\theta(u)/2)|}{\sin(\theta(u)/2)}
 \le |\Phi-Eu|+\eta^2/2+|z_-|/0.01
 <0.000043=\epsilon .
$$

The reference includes the changing amplitude of the positive-energy eigenvector.

## 3. Recover the spectral comparison

For the real reference $B_0=b\sin(\theta/2)$ we have $\|B-B_0\|_2\le\epsilon\|B_0\|_2$. Its unitary Fourier transform has at least half its squared norm in the accepted half-line $\omega_{\rm line}\ge Q-E$. The triangle inequality in that region and Plancherel give the actual accepted fraction

$$
 m_{\rm acc}\ge\left(\frac{1/\sqrt2-\epsilon}{1+\epsilon}\right)^2>0.49989 .
$$

The normalized line height is still at most $U/(2\pi)$. Therefore the cumulative distribution of $d=s-Q$ after weighting by $s+Q$ satisfies $F_d(y)\le\min(1,y/w)$ with $w=2\pi(0.49989)/U$. Applying [the same ordering argument](window.md) gives

$$
 \mathbb E s>0.5159,\qquad
 \frac{\mathbb E(1/k+1/r)}{(2/Q)\log((E+Q)/(E-Q))}<0.488 .
$$

Also $\omega(U)<0.500000201$, far below this lower bound on the **mean** daughter energy. The background shift of the parent frequency alone cannot explain the excess. Comparing line shapes cannot replace the energy budget of a closed interacting system.

For nonnegative $b$, projecting onto the center phase at threshold gives an amplitude magnitude at least $[\cos((E-Q)U/2)-\epsilon]\int B_0du>0$. The lepton ceiling of [the single-insertion test](window.md) remains below 0.000002 for the specified batch. Its logarithmic criterion therefore extends to repeated copies of this spectrum under the same survival assumptions. Different emission times will generally have different spectra.

## 4. Numerical check and limits

Run **python3 -I -B spin.py**. The script checks the inequalities with rational arithmetic and integrates both the Weyl and the rotating-basis equations. For a squared-sine pulse, sampling 768 Gaussian nodes gave a largest fractional amplitude error near $3.01\times10^{-5}$ and a relative envelope error in the square-integral norm near $1.65\times10^{-5}$. The two mode solutions differed by less than $10^{-10}$ in absolute amplitude. These samples test the derivation. The uniform bound follows from the analytic estimate.

The result concerns the distribution **per emitted pair** under the stated preparation. It excludes absolute yield, other helicities, vacuum contributions, nonconformal daughter propagation, medium masses, backreaction, correlated emissions and collision dynamics. External switching is still imposed. A self-consistent calculation must determine the initial state and the source of the energy exchanged during production.
