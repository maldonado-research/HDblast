# A coherent spin state tests probability near the resonance

At width $w=0.035$, one opposite-charge spin state fails a necessary quantum probability check between pair energies $0.97851693M$ and $0.98650348M$. The largest real amplitude in this band is 0.51390524, compared with the allowed upper limit 0.5. At that point the complex amplitude must change by at least 1.94% of its magnitude. This test diagnoses the prescribed pole-plus-exchange amplitude near the resonance. Determining how a correction affects pressure requires a corrected differential cross section and a transport calculation.

## Finite-mass derivation

Let $x=s/M^2$, $d=m^2/M^2$, $M/m=8300$, $\beta=\sqrt{1-4d/x}$ and $g^2=12\pi w$. The timelike propagator contains the project's running imaginary part $w\beta(x+2d)M^2$. The spacelike vector propagator has a real mass. The labels $+$ and $-$ below denote physical helicities. For unlike charges choose the normalized coherent $J=1$ state $|\psi\rangle=(|+-\rangle-|-+\rangle)/\sqrt{2}$ in the chosen rotation convention. A phase change on one basis state changes both the displayed state and its matrix representation. The expectation $a=\langle\psi|a^1|\psi\rangle$ is invariant under this change. For a contractive physical scattering operator $S$, Cauchy–Schwarz gives $|\langle\psi|S|\psi\rangle|\leq1$. With $S=1+2ia^1$ the scalar expectation obeys $|a-i/2|\leq1/2$, even if the spin state scatters to other states. [Helicity partial waves, Jacob and Wick](https://doi.org/10.1016/0003-4916(59)90051-X) · [Finite-mass normalization, Eq. 2](https://arxiv.org/abs/1805.07306)

Using positive- and negative-energy Dirac spinors normalized to $2E$, rotate both final spinors about the $y$ axis and put $z=\cos\theta$. The diagonal and off-diagonal spinor numerators in the transverse two-state block are

| Contraction | Diagonal | Off-diagonal |
|---|---:|---:|
| $N_s=(\bar v_2\gamma_\mu u_1)(\bar u_3\gamma^\mu v_4)$ | $-s(1+z)$ | $s(1-z)$ |
| $N_t=(\bar u_3\gamma_\mu u_1)(\bar v_2\gamma^\mu v_4)$ | $(s-2m^2)(1+z)$ | $-2m^2(1-z)$ |

The amplitude is $g^2(D_sN_s-D_tN_t)$. The two Wigner weights are $(1+z)/2$ and $(1-z)/2$ respectively. Integrating the weighted expectation with $\beta/(32\pi)$ gives $a=a_s+B$, with $u=(1-z)/2$ and

$$
a_s=\frac{-w\beta x}{x-1+i w\beta(x+2d)},\qquad
B=\frac{3w\beta}{2}\int_0^1
\frac{(x-2d)(1-u)^2+2d u^2}{1+(x-4d)u}\,du .
$$

The integrand is positive above threshold. On the lower shoulder, where $x-1=-w\beta(x+2d)$, the pole contributes $[x/(x+2d)](1+i)/2$. The positive exchange term pushes the real part beyond 0.5 whenever $B>d/(x+2d)$. In the massless limit the pole is exactly at $(1+i)/2$ there, and the exchange term is positive for every $w>0$. For narrow widths and $d=0$, $B/w$ on the shoulder tends to $(3/2)(4\ln2-5/2)\simeq0.40888$.

At the maximum of the real part, $\sqrt{s}/M=0.98295946$, the amplitude is $0.51390524+0.50039381i$. Its distance from the allowed disk is $\max(0,|a-i/2|-1/2)=0.01390539$. At $\sqrt{s}=M$ the relative minimum change is 0.02047%. Energies outside the quoted real-part band can still violate the disk condition or another partial-wave condition. The quoted changes constrain this particular complex spin amplitude.

## Two possible elastic phase prescriptions

In the massless limit this transverse combination is the single vector-pole spin eigenchannel. Its isolated $S_s=(x-1-iwx)/(x-1+iwx)$ has unit modulus. Two illustrative completions of the same real Born background $B$ are

$$
S_{\rm product}=S_s\frac{1+iB}{1-iB},\qquad
a_{K}=\frac{K_s+B}{1-i(K_s+B)},\qquad K_s=\frac{-wx}{x-1}.
$$

Both are exactly elastic in this single channel and agree with the pole-plus-background amplitude to first order in $w$ at fixed $x\ne1$. At the lower shoulder, their amplitudes are $0.499807+0.513902i$ and $0.499952+0.506904i$, respectively. At the pole they also differ. These examples demonstrate the freedom in choosing a correction. A fully predictive model needs coupled helicities, consistent channels and a prescription for higher orders.

Run `python -I -B resonance.py --output RESONANCE.json`. The calculation uses NumPy and SciPy. Independent four-spinor contractions check every entry of both numerator blocks, and direct quadrature checks the analytic integral. [Implementation](resonance.py) · [Numerical results](RESONANCE.json)
