# Why smooth switching can still give infinite energy

[Study guide](README.md) · [Coefficient calculation](window.py) · [Eight comparisons](window.csv) · [Original finite-time kernel](../HDBLAST_PLASMA_20261215/duration.md)

**A smooth time window can give finite energy for every individual decay and a logarithmically divergent energy for the population.** This happens when particles keep arriving until the readout and each receives a full-strength window squeezed into its remaining time. The youngest particles dominate the high-frequency tail. Reducing the amplitude of the shortest windows gives a finite comparison and quantifies how the result depends on the imposed time scale.

These statements concern the bare first-order spectrum of the specified experiment. Its external time window can supply energy. The divergence diagnoses the preparation and readout prescription. It cannot establish a physical infinity or the amount of heat produced in the universe.

## 1. A one-dimensional spectrum for the whole pair

Keep the [previous assumptions](../HDBLAST_PLASMA_20261215/duration.md). Momenta and energies are comoving in units of the oscillating field mass $m$. Write $v=\ln a$, $z$ for the birth time, $T$ for the observation time, $g=5.1\times10^{-7}$, $q=H/(gm)$ and $d\chi=e^{-v}dv/(gq)$ for dimensionless conformal time. Set

$$
 \mu=0.01,\quad \kappa=\sqrt{1-4\mu^2},\quad
 P=\tfrac12\kappa e^z,\quad \Omega=\sqrt{P^2+a^2\mu^2},\quad
 t=\chi(v)-\chi(z),\quad L=\chi(T)-\chi(z).
$$

The spin-averaged parent has rest width $\eta\mu m$. Use leading adiabatic spinors, massless daughters, spontaneous emission and a common direction-independent amplitude $h_L(t)$. Parents contribute incoherently. A probability computed to this order is a diagnostic that excludes repeated reactions.

For scalar and lepton momentum magnitudes $k,y$, the angular region $|P-k|\le y\le P+k$ becomes a half-strip,

$$
 \sigma=k+y-P\ge0,\qquad u=(k-\sigma/2)/P\in[0,1],
 \qquad dk\,dy=P\,du\,d\sigma .
$$

Here $P+\sigma$ is the pair energy. Writing $\theta_L$ for the angle between the parent and lepton, the two angular factors separate exactly,

$$
 \frac{y(1-\cos\theta_L)}{2}=\frac{\sigma u}{2},\qquad
 \frac{y(1+\cos\theta_L)}{2}=(\sigma/2+P)(1-u).
$$

The remaining helicity amplitudes are Fourier transforms,

$$
 F_\pm(\sigma,L)=\int_0^L h_L(t)b_\pm(t)e^{i\phi(t)-i\sigma t}\,dt,\qquad
 b_\pm=\sqrt{1\pm P/\Omega},\quad
 \phi(t)=\int_0^t(\Omega(s)-P)\,ds.
$$

Using the previous normalization $2|Y|^2/(32\pi^2P)=\eta/(\pi P)$ and integrating over $u$ yields the pair probability density

$$
 \boxed{n_L(\sigma)=\frac{d\mathcal P_L}{d\sigma}
 =\frac{\eta}{4\pi}\left[\sigma|F_+|^2+(\sigma+2P)|F_-|^2\right].}
$$

The subscript $L$ denotes age. Multiply this density by $P+\sigma$ for the pair energy spectrum. To recover the scalar energy instead, multiply the two terms separately by $\sigma/2+2P/3$ and $\sigma/2+P/3$, respectively. These follow by averaging $k=\sigma/2+Pu$ with weights $u$ and $1-u$. The lepton has the complementary share.

## 2. What the time window costs

A box $h_L=1$ on $0<t<L$ jumps at both endpoints. At any fixed $L>0$, integration by parts gives the endpoint difference divided by $i\sigma$ in $F_\pm$, up to $O(\sigma^{-2})$. Since $b_+^2+b_-^2=2$, the sum of the four squared endpoint terms is 4. Cross terms oscillate with frequency $L$ in $\sigma$. Cutting the spectrum at $\sigma=\Lambda$ gives

$$
 \mathcal P_L(\Lambda)=\frac{\eta}{\pi}\ln\Lambda+O(1),\qquad
 E_L(\Lambda)=\frac{\eta}{\pi}\Lambda+O(\ln\Lambda).
$$

Now let $h_L(t)=w(t/L)$ on this interval and zero outside. The smooth comparisons use real functions on $0\le r\le1$ with $w=w'=0$ at both ends. Define $D_j=\int_0^1 |w^{(j)}(r)|^2\,dr$.

| Window | $w(r)$ | $D_1$ | $D_2$ |
|---|---|---:|---:|
| Hann | $\sin^2(\pi r)$ | $\pi^2/2$ | $2\pi^4$ |
| Odd | $\sin^2(\pi r)\sin(2\pi r)$ | $\pi^2$ | $10\pi^4$ |

Each shape is smooth inside the interval. Three integrations by parts give $F_\pm=O(\sigma^{-3})$ at fixed $L$, sufficient for finite number and energy. The key issue is uniformity in $L$.

Set $x=\sigma L$ and define

$$
 G_\pm(x,L)=F_\pm(x/L,L)/L
 =\int_0^1 w(r)b_\pm(Lr)e^{i\phi(Lr)-ixr}\,dr .
$$

The prescribed expanding background and $P(z)$ vary smoothly up to $z=T$. At zero age, $b_\pm\to\sqrt{1\pm\kappa}$. Writing $\widehat w(x)=\int_0^1 w(r)e^{-ixr}dr$, we have

$$
 G_\pm(x,L)=\sqrt{1\pm\kappa}\,\widehat w(x)+O\!\left(\frac{L}{1+x^3}\right),\qquad
 |G_\pm(x,L)|\le\frac{C}{1+x^3}.
$$

Indeed the difference in the smooth multipliers $b_\pm(Lr)e^{i\phi(Lr)}$ from their limiting constants is $O(L)$ together with its first three $r$ derivatives. Multiply by $w$ and integrate by parts three times for $x>1$, using the two vanishing endpoint conditions. For bounded $x$ use the integral directly. The uniform bound on the finite age interval follows from the same estimates.

Changing variables in the pair energy gives

$$
 E_L=\frac{\eta}{4\pi L}\int_0^\infty (x+PL)
 \left[x|G_+|^2+(x+2PL)|G_-|^2\right]dx .
$$

For real $w$, Parseval gives $\int_0^\infty x^{2j}|\widehat w|^2 dx=\pi D_j$ for $j=1,2$ because the zero extension has square-integrable weak derivatives through order two. Thus

$$
 \boxed{E_L=\frac{\eta D_1}{2L}+O(1)\qquad(L\to0).}
$$

The integrated pair probability stays bounded as $L\to0$. Its energy grows because the characteristic comoving frequency rises as the window shrinks. The leading term depends on the window derivatives even for the odd shape whose zero-frequency transform vanishes.

## 3. Integrating over parent births

Use the full incoming shell capacity of the [emission calculation](../HDBLAST_PLASMA_20261215/source.md), with $q=q_i e^{-3v/2}$, $q_i=20$, and $\beta$ from its [initial state](../HDBLAST_SEQUENCE_20261215/late.csv). The comoving count per $dz$ is $B(z)=2\kappa^3 e^{3z}/\beta$. Count units are $\rho_0/m$ and energy units $\rho_0=3M_{\rm Pl}^2(gm)^2$ with the respective factors $a^3$ and $a^4$ absorbed. Let $L_{\max}=\chi(T)-\chi(0)$. For the age density,

$$
 A(L)= B(z)\left|\frac{dz}{dL}\right|=B(z)gq(z)e^z,\qquad
 A_0=A(0)=\frac{2\kappa^3 gq_i}{\beta}e^{5T/2}>0 .
$$

As $A(L)=A_0+O(L)$ at the young end, the total energy from ages $L\ge\epsilon$ grows as $D\ln(L_{\max}/\epsilon)+O(1)$ where

$$
 \boxed{D=\frac{\eta A_0 D_1}{2}.}
$$

For a general nonnegative birth density the criterion at this end is $\int_0^\delta A(L)\,dL/L<\infty$ for some $\delta>0$, provided the same nonzero compressed window is used. Even a long but finite observation horizon cannot remove the divergence if the birth rate remains positive right up to it.

**Check with a frequency cutoff.** The pair count density $\mathcal N(\sigma)=\int_0^{L_{\max}} A(L)n_L(\sigma)\,dL$ can also be reduced by $x=\sigma L$,

$$
 \sigma^2\mathcal N(\sigma)=\frac{\eta}{4\pi}\int_0^{\sigma L_{\max}}
 A(x/\sigma)x^2\left[|G_+(x,x/\sigma)|^2+
 (1+2P/\sigma)|G_-(x,x/\sigma)|^2\right]dx .
$$

Here $P$ belongs to the birth at age $x/\sigma$. The bounds in section 2 give an integrable majorant proportional to $x^2/(1+x^3)^2$ at large $\sigma$. The errors from varying age cost $O(1/\sigma)$ since even $x^3/(1+x^3)^2$ is integrable. Extending the limiting integral to infinity costs $O(\sigma^{-3})$. Hence $\mathcal N(\sigma)=D/\sigma^2+O(\sigma^{-3})$. Since $P$ remains bounded, the total pair energy integrated through $\Lambda$ is $D\ln\Lambda+O(1)$. The leading coefficient for each daughter is $D/2$ because both have energy $\sigma/2+O(1)$.

| $\eta$ | Horizon $T$ | $D$ for Hann | $D$ for odd |
|---:|---:|---:|---:|
| $10^{-10}$ | 0.31486 | $7.4812\times10^{-15}$ | $1.4962\times10^{-14}$ |
| $10^{-8}$ | 0.0258997 | $3.6328\times10^{-13}$ | $7.2655\times10^{-13}$ |
| $10^{-6}$ | 0.00253203 | $3.4266\times10^{-11}$ | $6.8532\times10^{-11}$ |
| $10^{-4}$ | 0.000252628 | $3.4071\times10^{-9}$ | $6.8143\times10^{-9}$ |

These numbers give the asymptotic increase in the comoving energy integral per unit of natural log cutoff. They are small, so apparent numerical stability over a modest range of cutoffs could miss the divergence.

## 4. A finite replacement and its price

Multiply the amplitude by $R(L)=\min(1,L/L_\star)$ for a fixed conformal time $L_\star>0$. This multiplies the number and energy integrals at each age by $R^2$. The youngest contributions to the ensemble energy now scale as $L\,dL$. More generally the condition is $\int_0^\delta A(L)R(L)^2\,dL/L<\infty$. A power-law amplitude proportional to $L^\nu$ at small age suffices for every $\nu>0$ when $A$ stays bounded.

The capped spectrum has the sharper tail

$$
 \boxed{
 \lim_{\sigma\to\infty}L_\star^2\sigma^4\mathcal N_{\rm capped}(\sigma)
 =\frac{\eta A_0D_2}{2}.}
$$

In the frequency-cutoff calculation the extra factor $(\sigma L_\star)^2 R(x/\sigma)^2$ tends to $x^2$ and is bounded by $x^2$. The majorant $x^4/(1+x^3)^2$ is still integrable. Parseval with $j=2$ gives the displayed result. At fixed $L_\star$ the missing pair energy above $\Lambda$ is asymptotic to $\eta A_0 D_2/(4L_\star^2\Lambda^2)$. The bound is not uniform as the cap scale is taken to zero. Integrating the small-age formula instead gives

$$
 E_{\rm capped}=D\ln(L_{\max}/L_\star)+O(1)
 \quad\text{as } L_\star\to0.
$$

This construction suppresses the youngest parents by hand. Both the compressed window and the replacement refer to a chosen future readout time. They provide tests of the finite-time kernel. They supply no causal plasma interaction, unique cutoff scale or energy-conserving reheating history. A physical calculation would need a specified preparation, a definition of observed particles or stress energy with dressing and vacuum terms treated consistently, and a test of energy exchange with the source. A finite soft-momentum integral alone cannot settle those questions.

## 5. Reproduction

Run **python3 -I -B window.py** with NumPy to check [window.csv](window.csv). Add **--write** to rebuild the table. The [script](window.py) reads the four [previous horizons](../HDBLAST_PLASMA_20261215/duration.csv) and the seed row of the emission model. It checks the angular weights and scalar energy moments by quadrature in the original angle formula. It compares direct time-domain integrals for $D_1,D_2$ with their trigonometric values and an independent Fourier calculation.

The magnitudes of the Hann and odd transforms, respectively, are the absolute values of

$$
 \frac{4\pi^2 \sin(x/2)}{x(x^2-4\pi^2)},\qquad
 \frac{24\pi^3 \sin(x/2)}{(x^2-4\pi^2)(x^2-16\pi^2)}.
$$

The apparent poles are removable. The code integrates $x^{2j}|\widehat w|^2$ using 20 Gauss nodes per interval of length $2\pi$ up to $X=2048\pi$. In the tail it bounds the rational correction to the leading inverse power by its values at infinity and $X$. For $p>1$, twice integrating by parts gives

$$
 \left|\int_X^\infty x^{-p}\sin^2(x/2)\,dx-\frac{X^{1-p}}{2(p-1)}\right|
 \le p X^{-p-1}.
$$

The resulting tail bracket has width below $2\times10^{-9}$ of the full moment. Floating-point quadrature on the finite interval is a numerical check. The asymptotic coefficients follow analytically above.

The columns are $\eta,T$, window, $D_1,D_2,A_0,D,D/2$ and $\eta A_0D_2/2$. The last value is the coefficient of $1/(L_\star^2\sigma^4)$ in the capped pair number spectrum.
