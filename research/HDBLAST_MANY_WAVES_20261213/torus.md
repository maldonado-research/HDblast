# Eight spatial waves can share one wavelength

A charge at one position can see an electric vector that turns as the waves evolve. We can still bound the energy of the whole sector by testing a thin neighborhood of a Clifford torus. On the torus the profiles point along a common line and retain independent angular patterns. Close to it the accumulated transverse force has a controlled mean square. This allows a quantum scattering comparison that retains all phases.

For **five waves of curl 12** we obtain an absolute modified density below $8.82\times10^{-16}$ in shell units. Its ratio to scalar kinetic density is below $1.27\times10^{-13}$ over $300000\le s\le.002\lambda$. The construction also works for eight waves at each odd curl from 35 to 97. The table describes separate systems at **one wavelength at a time**. Including several different wavelengths together or arbitrary profiles at one wavelength requires another comparison.

## 1. Scope and numerical bounds

Use the [finite shell model](../HDBLAST_INITIAL_STATE_20261213/logshell.md) with the profiles below, either incident history and resolution, either contact gap prescription, $|x(0)|^2\le10^{-35}$, $y(0)=0$, $q=.303$, $0\le C_0\le I$ and $D(0)\le10^{-28}$. The logarithmic or zero subtraction is fixed throughout. The proof also works with the [matched coefficients](../HDBLAST_AFTER_CONTACT_20261213/calibration.md) when their shell hypotheses hold. The cutoff $K$ is fixed in $[K_0,2.5\times10^{10}]$. Each position retains a full local Dirac problem with no transport between positions, no magnetic deflection or collisions.

The following bounds hold from contact through proper time .002. Use **every other integer** in each range of curl $n$, starting at the first. The third column is a trial radius for the weighted impulse below. Both $R$ and $K_0$ are shown in millions. The last column is a lower bound on charged excitation at a hypothetical first hit of $R$. It exceeds the total available budget and excludes that hit.

| Curl $n$ | Number of waves | $R/10^6$ | $K_0/10^6$ | $Q_+$ below | Cost above |
|---|---:|---:|---:|---:|---:|
| 3 | 2 | 20 | 30 | 570000 | 1000000 |
| 4 to 12 | 3 | 120 | 220 | $3.7\times10^7$ | $4.8\times10^7$ |
| 12 | 5 | 1000 | 2500 | $4.4\times10^9$ | $4.8\times10^9$ |
| 3 to 5001 | 2 | 4800 | 7000 | $9.7\times10^{11}$ | $9.8\times10^{11}$ |
| 4 to 1500 | 3 | 5800 | 11000 | $7.75\times10^{11}$ | $7.85\times10^{11}$ |
| 5 to 601 | 4 | 6000 | 13000 | $5.3\times10^{11}$ | $5.7\times10^{11}$ |
| 8 to 400 | 5 | 7500 | 17000 | $6.8\times10^{11}$ | $7.5\times10^{11}$ |
| 11 to 241 | 6 | 6500 | 16000 | $4.1\times10^{11}$ | $4.15\times10^{11}$ |
| 24 to 160 | 7 | 7100 | 19000 | $4.25\times10^{11}$ | $4.35\times10^{11}$ |
| 35 to 97 | 8 | 8300 | 24000 | $5.2\times10^{11}$ | $5.5\times10^{11}$ |

All rows give an absolute modified density below $2\times10^{-13}$ and a late ratio below $2.88\times10^{-11}$. These are conservative ceilings. They do not estimate the actual number of particles or the temperature. The [arithmetic checker](torus.py) uses rational bounds throughout.

## 2. A band of nearly aligned fields

On the unit three-sphere put $\theta=z_1dz_2-z_2dz_1$, $N=n-2$, $d=$ the number of waves, and $M=d-1$. In this section $M$ denotes the highest angular frequency. For $m=-M,-M+2,\ldots,M$, set
$$
 Z_m=\sqrt{(N+1){N\choose(N+m)/2}}\,z_1^{(N+m)/2}z_2^{(N-m)/2},
 \qquad s_m=(N+1)2^{-N}{N\choose(N+m)/2}.
$$
For each $m>0$ take the two polynomials
$$
 P_{m,c}=(Z_m+Z_{-m})/\sqrt2,\qquad
 P_{m,s}=(Z_m-Z_{-m})/(i\sqrt2).
$$
Also take $P_0=Z_0$ when $M$ is even. Each profile is the real part of $P\theta$. The forms $\eta=\operatorname{Im}\sum_j\bar z_j dz_j,\operatorname{Re}\theta,\operatorname{Im}\theta$ are orthonormal. With this orientation $d\theta=2i\eta\wedge\theta$ and $dP=iNP\eta+Q\theta$ for a homogeneous holomorphic polynomial. Hence $*d(P\theta)=nP\theta$. The real profiles are orthonormal in volume average because their pointwise inner product is $\operatorname{Re}(P\bar P')$, the monomials are orthogonal by the phases, and the displayed combinations are unitary. The squared monomial norm follows by integrating $t^{(N+m)/2}(1-t)^{(N-m)/2}$ over $0\le t\le1$.

Write $z_1=\sqrt t\,e^{i\phi_1}$, $z_2=\sqrt{1-t}\,e^{i\phi_2}$ with independent uniform phases and $t$ uniform on $[0,1]$. Use $\Phi=(\phi_1+\phi_2)/2$, $\psi=(\phi_1-\phi_2)/2$, $h=t-1/2$. In axes $\operatorname{Re}(e^{iN\Phi}\theta),\operatorname{Re}(i e^{iN\Phi}\theta)$ the parallel and perpendicular coefficients come from the real and imaginary parts of
$$
 e^{-iN\Phi} Z_m=\sqrt{s_m}\,e^{im\psi}r_m(h),\qquad
 r_m(h)=(1+2h)^{(N+m)/4}(1-2h)^{(N-m)/4}.
$$
At $h=0$ all the combined polynomials are real in these axes. The longitudinal row after division by $\sqrt{s_m}$ has entries $f_{m,c}=\sqrt2\cos(m\psi)$, $f_{m,s}=\sqrt2\sin(m\psi)$, and $f_0=1$ when present. Their angular mean products give the identity since products involve only even frequencies in $\psi$. Pointwise $|f|=\sqrt d$. The axis need only be measurable. A change of angular branch reverses both axes for odd $N$.

The derivative of $r_m$ at zero equals $m$. The first derivative of the longitudinal row vanishes. The derivative $v$ of the transverse row in the same normalization has entries $m f_{m,s},-m f_{m,c}$ and zero for $m=0$. Therefore $|v|\le M\sqrt d$ and $\mathbb E(v\cdot b)^2\le M^2 |b|^2$ for every real vector $b$, where $\mathbb E$ averages the two phases.

For $|h|\le 10^{-5}$ the first and second derivatives of $\log r_m$ are bounded in magnitude by 8 and 10001. Consequently $|r_m-1-mh|\le6000h^2$. By unitarity the error norm of either real row after taking the first Taylor polynomial is at most $6000\sqrt d\,h^2$.

## 3. First hit and available energy

Let $A'=y$, $A(0)=0$, in conformal time. Write $b_j=\sqrt{s_{m(j)}}A_j$ and stop at a proposed first hit $|b(T)|=R$ or the shell deadline. The variable $T$ is conformal and $T\le T_*=906000$. Up to a hit $|A|\le R/\sqrt{s_M}$ because the smallest central weight used is $s_M$. As all the modes have the same curl, $x=x(0)+c A$, $c=n/(a_0\lambda)$. The weighted magnetic peak satisfies
$$
 P_{\max}=\max\frac{|x|^2}{2c}\ \le\
 4\times10^{-27}+3.17\times10^{-18} R/\sqrt{s_M}
   +\frac{5.65\times10^{-9}nR^2}{24s_M}.
$$
The [integrated mass-work bound](../HDBLAST_FIRST_PULSE_20261213/masswork.md) gives $\max Q_+<2\max(P_{\max},10^{-12})$. Its argument uses $x'=cy$, the projected work identity, the spatial mean square of the local field equal to $|y|^2$, and the shell enclosures. All hold here. For the range checks, $s_M/n$ has successive ratio
$$
 \frac{(N+3)(N+2)^2}{(N+4)((N+2)^2-M^2)}
$$
under $N\mapsto N+2$. This ratio is at least one precisely when $M^2\ge(N+2)^2/(N+4)$. The right side increases, so a minimum of $s_M/n$ occurs at one of the two ends of each row. The checker also uses $s_M>1/100$ throughout.

These estimates work within the same bootstrap as the [finite shell proof](../HDBLAST_INITIAL_STATE_20261213/logshell.md). The initial gap, trace, signed density and scalar acceleration comparisons require the energy and mass identities and the same seed and quantum energy bounds. They place no further condition on the number of orthonormal profiles. In each row $\epsilon Q_+/\alpha^4<2\times10^{-13}$ strictly before and at a proposed hit. This closes the provisional shell estimates until that hit. In particular the scalar velocity is above .118 on the stated late interval. The gravitational shift costs at most $2.2\times10^{-48}$ with negative sign.

## 4. Integrated transverse cost

Suppose the hit occurs. Put $D_d$ equal to $\sqrt d$ rounded upwards to the next multiple of $10^{-15}$, and take
$$
 U=\left\lfloor 3\sqrt{\frac{(D_d+10^{-5})R}{3.141 T_*}}\right\rfloor+1,\quad
 H=\frac{10U}{RM},\quad e_1=\frac{6000D_d H}M,\quad e_2=6000D_d H^2.
$$
Retain only $|h|\le H$. The checker verifies $H\le10^{-5}$ and $e_2<10^{-5}$. Let $F$ be the local impulse and $L=|F_\parallel(T)|$. Define
$$
 \ell=(|f\cdot b(T)|-e_2 R)_+,\qquad
 J=\frac{\left(\int_0^T(v\cdot b)^2\,d\eta\right)^{1/2}}{MR\sqrt{T_*}},
 \qquad B=\sqrt{(J+e_1)^2+.01}.
$$
Then $\ell\le L\le (D_d+10^{-5})R$. The triangle inequality and orthogonality on the torus give
$$
 (1-e_2)^2 R^2\le\mathbb E\ell^2\le R^2,\qquad
 \mathbb E J^2\le1,\qquad \mathbb E B^2\le(1+e_1)^2+.01=:b_2 .
$$
By the transverse Taylor estimate,
$$
 \int_0^T |F_\perp|^2 d\eta\le T_* M^2 R^2 h^2 B^2,\qquad
 |F_\perp|\le B_*:=HMR(D_d+e_1).
$$
The second bound holds at every time. Throughout the selected band $L+B_*+U<K_0$. No condition on the size of $F$ outside this band is needed.

## 5. A lower bound on energy at the hit

Apply the [two-spin scattering proof](../HDBLAST_PAIR_SOURCE_20261213/cone.md) at a single position on the actual history, using first the instantaneous vacuum as comparison input. Orient the longitudinal axis by the terminal sign and use the trimmed longitudinal interval $[\delta L,(1-\delta)L]$ with $\delta=.003$, $\rho=1-2\delta$, and transverse momentum disk of radius $U$. The logarithmic scattering inequality uses the **time integral** of $m_{\rm mass}^2+|p_\perp+F_\perp|^2$. The linear cross term averages to zero over transverse azimuth before exponentiation. With $\mu=.28612$ as a mass upper bound and $q=.303$, the gain at the position is at least
$$
 \frac{q^2\rho^2 L^3}{2\pi^3\mathrm e T_*}
 \exp\!\left[-\frac{\pi T_*}{\rho L}(\mu^2+M^2R^2h^2B^2)\right]
 (1-e^{-\pi T_* U^2/(\rho L)}) .
$$
The final factor exceeds .999 by the choice of $U$. In the rest replace $L$ by $\ell$ by monotonicity, assigning zero when $\ell=0$. The squared endpoint error integrated over the selected positions is at most
$$
 E=2H\frac{q^2 U^2[\mu^2+(U+B_*)^2]}{4\pi^2\delta}.
$$

Integrate the Gaussian in $h$ **before** taking angular averages. Its half-width in the scaled variable is at least $HMRB\sqrt{\pi T_*/(\rho\ell)}\ge3$ since $B\ge.1$. The fraction of the full Gaussian beyond this interval is bounded by $e^{-9}/(3\sqrt\pi)<.001$. The resulting integrated gain is at least
$$
 \frac{.999^2 q^2 \rho^{5/2}}{2\pi^3\mathrm e T_*^{3/2} MR}
 \mathbb E\left[\frac{\ell^{7/2} e^{-a/\ell}}{B}\right],
 \qquad a=\frac{\pi T_*\mu^2}{\rho}.
$$

For $X=\ell^{7/2}e^{-a/\ell}/B$, Hölder gives
$$
 \mathbb E[\ell^2 e^{-4a/(7\ell)}]
 =\mathbb E[X^{4/7} B^{4/7}]
 \le (\mathbb E X)^{4/7}(\mathbb E B^{4/3})^{3/7}
 \le (\mathbb E X)^{4/7} b_2^{2/7}.
$$
The left side is at least $(1-e_2)^2 R^2-4aR/7$ by $e^{-u}\ge1-u$. Thus a valid lower gain is
$$
 G=\frac{.999^2 q^2 \rho^{5/2}R^{5/2}}{2\pi^3\mathrm e T_*^{3/2} M\sqrt{b_2}}
 \left[(1-e_2)^2-\frac{4a}{7R}\right]^{7/4}.
$$

Finally the [initial covariance comparison](../HDBLAST_INITIAL_STATE_20261213/logshell.md) can be restricted to the selected positions. The endpoint frequency ratio there is at most $1+K/.28$ since $|F(T)|<K$ and the mass decreases. Therefore
$$
 \sqrt{D(T)}\ge \sqrt G-\sqrt E-4\times10^{-9}.
$$
This step uses a nonnegative excitation outside the selected band. It does not require the charge dynamics to be small there. The checker verifies that the right side exceeds the square root of the cost in each row. This contradicts $D(T)\le Q_+(T)$, excluding the proposed hit. The conclusions are local to this finite quantum model and do not bound modes omitted from its evolution.
