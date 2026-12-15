# How much energy does the time window assign to a pair?

[Study guide](README.md) · [Window analysis](window.md) · [Calculation](moments.py) · [36 comparisons](moments.csv)

**The smooth window can assign more energy to a pair than its parent would carry at readout.** At the fastest width, reducing the time scale below which the youngest parents are suppressed changes the energy ratio from 1.54 to 7.87. The count approaches a finite limit while the energy continues growing. This calculation uses externally timed amplitudes, so the excess cannot be interpreted as heat produced by the parent gas alone.

## 1. Comparison at fixed readout

Keep the [pair spectrum](window.md), dimensionless conformal age $L$ and readout $T=\ln a$. Take $q=q_i e^{-3v/2}$, $q_i=20$, $g=5.1\times10^{-7}$ and a completely filled parent shell at every birth $z\in[0,T]$. The calculation adds the independent first-order probabilities for these parents. Use a Hann window with an additional factor on the amplitude,

$$
 h_L(t)=a_L \sin^2(\pi t/L),\qquad
 a_L=\min(1,L/L_\star),\qquad
 L_{\max}=\frac{2(e^{T/2}-1)}{gq_i},\qquad
 \epsilon=L_\star/L_{\max}.
$$

The factor removes the divergent contribution from arbitrarily young particles at each fixed $\epsilon>0$. Changing $L_\star$ changes the preparation and readout model. In particular the shape depends on the chosen final time. The rows are separate experiments.

Let $N$ be the comoving count of pairs, $E$ their comoving energy and $R$ the comoving energy the corresponding free parents would have at readout. Each parent in $R$ is weighted by the same transition probability as in $N$. The parent momentum is $P=\kappa e^z/2$. The comparison includes its rest mass through $\Omega(T,z)=\sqrt{P^2+\mu^2e^{2T}}$.

| $\eta$ | $T$ | $E/R$ at $\epsilon=1$ | At $10^{-2}$ | At $10^{-8}$ |
|---:|---:|---:|---:|---:|
| $10^{-10}$ | 0.31486 | 1.00011 | 1.00061 | 1.00218 |
| $10^{-8}$ | 0.0258997 | 1.00499 | 1.01706 | 1.06239 |
| $10^{-6}$ | 0.00253203 | 1.05403 | 1.18509 | 1.68095 |
| $10^{-4}$ | 0.000252628 | 1.54453 | 2.86568 | 7.86800 |

The widths label different horizons. At fixed $T$, both $E$ and $R$ scale linearly with $\eta$ and their ratio is independent of it. The strongest discrepancy here occurs at the shortest horizon. In that example, reducing $\epsilon$ from $10^{-7}$ to $10^{-8}$ increases the count by about six parts in a hundred million but the assigned pair energy by nearly 12%.

Had every event conserved energy locally at its emission time, the pair would carry $\Omega(v,z)\le\Omega(T,z)$ in these comoving units. The massless pair keeps this comoving energy as it propagates freely. Thus $E>R$ rules out that particular interpretation of the calculated probabilities. A finite observation window permits off-shell contributions and can model external work. The calculation does not include the stress of the switching source, interaction energy or a subtraction for particle dressing. It gives no measured energy nonconservation or self-consistent change in the cosmic expansion.

## 2. Integrating to infinite frequency

For $r=t/L$ define $A_\pm(r)=\sin^2(\pi r)b_\pm(Lr)e^{i\phi(Lr)}$, omitting $a_L$ until the end. Extend by zero outside $[0,1]$. Use the Fourier transform with factor $e^{-ixr}$ and the moments

$$
 m_{j,\pm}=\int_0^\infty\frac{dx}{2\pi}\,x^j|\widehat A_\pm(x)|^2,\qquad
 M_j=m_{j,+}+m_{j,-}.
$$

Changing variables to $x=\sigma L$ in the pair spectrum gives, per parent,

$$
 n=\frac{\eta a_L^2}{2}(M_1+2PLm_{0,-}),\qquad
 e=Pn+\frac{\eta a_L^2}{2}\left(\frac{M_2}{L}+2Pm_{1,-}\right).
$$

Integrate $(n,e,\Omega(T,z)n)$ with birth measure $2\kappa^3 e^{3z}\,dz/\beta$ to obtain $(N,E,R)$. As in the [original normalization](../HDBLAST_PLASMA_20261215/bound.md), a physical number density is multiplied by $ma^3/\rho_0$ and an energy density by $a^4/\rho_0$. In terms of $\lambda=L/L_{\max}$, $U=e^{T/2}$ and $d=U-1$, the measure in increasing $\lambda$ becomes $4\kappa^3d(U-d\lambda)^5\,d\lambda/\beta$.

A time-domain projection avoids choosing a frequency cutoff. Write $B=-iA'$ for either helicity so $\widehat B=x\widehat A$. The absence of endpoint terms follows from the vanishing of $A$. Define $\mathcal J(f,h)=\mathrm{Re}\int_0^\infty \overline{\widehat f}\,\widehat h\,dx/(2\pi)$. Using $\int_0^\infty e^{ixu}dx=\pi\delta(u)+i\,\mathrm{PV}(1/u)$, then antisymmetrizing the numerator, gives

$$
 \mathcal J(f,h)=\frac12\mathrm{Re}\int_0^1 \overline{f(r)} h(r)\,dr
 -\frac{1}{4\pi}\int_0^1\!\!\int_0^1
 \frac{\mathrm{Im}\left[\overline{f(r)}h(s)-\overline{f(s)}h(r)\right]}{r-s}\,ds\,dr .
$$

The apparent pole is removable. Evaluate $m_0,m_1,m_2$ as $\mathcal J(A,A),\mathcal J(A,B),\mathcal J(B,B)$ respectively. The program uses disjoint Gauss nodes for the two arguments, differentiating the profile analytically. At zero age the rescaled profiles become real. The summed moments reduce to $M_0=3/8$ and $M_2=\pi^2/2$ by Parseval.

## 3. A check on the logarithmic term

As $\epsilon$ approaches zero, the [short-age result](window.md) implies

$$
 E(\epsilon)=D\log(1/\epsilon)+C+O(\epsilon),\qquad
 D=\frac{\eta gq_i\kappa^3 U^5\pi^2}{2\beta}.
$$

Indeed the integrand before amplitude suppression is $D/\lambda+O(1)$. On $0<\lambda<\epsilon$ the factor $(\lambda/\epsilon)^2$ turns its leading contribution into $D/2$, independent of $\epsilon$. The remaining logarithm comes from $\epsilon<\lambda<1$. The finite count and free-parent energy cannot cancel it. Define the slope ratio $[E(\epsilon)-E(10\epsilon)]/(D\ln 10)$. The last decade gives 1.000133, 1.000008, 1.000001 and 1.000000 in order of increasing width, rounded to six decimal places.

## 4. Reproduction

Run **python3 -I -B moments.py** to check the [table](moments.csv) or add **--write** to rebuild it. The inputs are the four [prior horizons](../HDBLAST_PLASMA_20261215/duration.csv) and $\beta$ from the [initial state](../HDBLAST_SEQUENCE_20261215/late.csv), case 0-16384, stretch 1, drag 0.3, charge parameter 1/3, start 20, model sweep. The columns give $\eta,T,\epsilon,N,E,R,E-R,E/R,D$ and the slope ratio. The last column uses zero for the initial row per width, which lacks a previous decade.

* Integrate each unsuppressed decade in log age and the suppressed region in $\lambda/\epsilon$. Refining the time grids from 20 and 21 to 32 and 33 nodes and the birth quadrature from 12 to 20 nodes changes $N,E,R$ by less than $10^{-10}$ in relative terms. The code checks the expected zero-age moments.
* A separate direct frequency sum for both helicities uses 4,096 uniform profile samples, zero padding by a factor of 32, a fast Fourier transform through the Nyquist frequency and three Richardson extrapolations of trapezoidal sums. For $\lambda=1,0.5,0.01$ at all four horizons the largest relative difference from the projected moments was $3.2\times10^{-11}$. Both methods use the same profile with different phase quadratures. These are numerical consistency checks within the prescribed model.
