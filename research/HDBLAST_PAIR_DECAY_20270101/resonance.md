# When can a wall send half the energy into pairs?

[Study](README.md) · [Decay into the gap](decay.md) · [Pulse calculation](resonance.py) · [Results](resonance.csv)

**A steady wave at one frequency can give an equal split between bulk pairs and radiation confined to the wall, with zero elastic reflection.** The wave reflected directly by the wall cancels the wave re-emitted by an excited surface mode. That cancellation takes time to develop. At this tuning, a pulse incident on an empty mode needs at least 58.53 energy lifetimes to keep total elastic reflection below one percent.

## One incident channel on one face

Work in a locally flat patch at rest, in units $\hbar=c=1$. The gap occupies $y>0$. Two **different** massless real scalar fields live there. A weak $\chi$ wave arrives at normal incidence. The outgoing particles of interest belong to $\phi$. On the wall, a massive real scalar $S$ couples to both and to a massless real scalar $\eta$ confined to its three spatial dimensions. With canonical kinetic terms, take the boundary potential

$$
 V=\frac{m_0^2 S^2}2+\frac{K\chi^2}2+\frac{\kappa\phi^2}2
     +\lambda S\chi+\frac{S}2(g\phi^2+b\eta^2)+V_4 .
$$

Here $K,\kappa>0$. The dimensions in powers of mass are $3/2$ for $\lambda$, zero for $g$ and one for $b$. Use a cutoff effective theory. For example, taking $m_*^2=m_0^2-\lambda^2/K>0$ and $V_4=(g\phi^2+b\eta^2)^2/(8m_*^2)$ completes the squares in $\chi,S$ and bounds the classical potential below. Counterterms set the vacuum and physical masses. We keep the leading widths and resum the isolated pole, neglecting smooth higher-order scattering, including that from $V_4$.

The incident quantum has zero tangential momentum. It can excite $S$ at rest along the wall. The wall takes up normal momentum, with negligible recoil energy in this local limit. Let $m$ be the physical resonance frequency. The leading partial energy decay rates are

$$
 \Gamma_\chi=\frac{\lambda^2}{m^2+K^2},\qquad
 \Gamma_p=\frac{g^2 m}{4\pi^3} Z_{\kappa/m},\qquad
 \Gamma_\eta=\frac{b^2}{32\pi m},\qquad
 \Gamma=\Gamma_\chi+\Gamma_p+\Gamma_\eta .
$$

The [pair integral](decay.md) supplies $Z_h$ for **one** gap at $h=\kappa/m$. Here $\Gamma_p$ labels that pair width. The wall channel has the ordinary two-body massless phase space $1/(8\pi)$, times $b^2/(2m)$ and the identical-particle factor $1/2$. We call its energy “heat” for bookkeeping. Freely streaming $\eta$ quanta can give isotropic radiation pressure after a directional average. Thermal equilibrium or a temperature would require further physics.

## The feedback fixes the reflection phase

Use time dependence $e^{-i\omega t}$ and incident amplitude one. Write $\chi=e^{-i\omega y}+r e^{i\omega y}$ and denote the wall amplitude by $s$. The boundary condition $\partial_y\chi=K\chi+\lambda S$ and the wall equation give

$$
 r=r_0+\frac{\lambda s}{i\omega-K},\qquad
 r_0=\frac{i\omega+K}{i\omega-K},\qquad
 D_0s=-\lambda(1+r),\qquad
 D_0=m_0^2-\omega^2+\Pi_{p,\eta}(\omega).
$$

Here $\Pi_{p,\eta}$ is the retarded self-energy of the two decay channels, with imaginary part $-\omega(\Gamma_p+\Gamma_\eta)$ at the pole. Eliminating $s$ gives

$$
 D=D_0+\frac{\lambda^2}{i\omega-K},\qquad
 \frac{r}{r_0}=1+\frac{2i\omega\,\Gamma_\chi(\omega)}{D},
 \qquad \Gamma_\chi(\omega)=\frac{\lambda^2}{\omega^2+K^2}.
$$

The extra term in $D$ has imaginary part $-\omega\Gamma_\chi(\omega)$ and also shifts the resonance. Thus the **same** coupling that drives $S$ changes its lifetime. Choose $\operatorname{Re}D(m)=0$. Near a weak narrow pole, $D\simeq-2m(\Delta+i\Gamma/2)$ with $\Delta=\omega-m$ up to wave function renormalization and slow frequency dependence. In particular,

$$
 r\simeq r_0\left(1-\frac{\Gamma_\chi}{\Gamma/2-i\Delta}\right).
$$

To see the complete energy balance, choose real couplings in time-reversed channel bases with unit flux. Let $v$ have component $\sqrt{\Gamma_\chi}$ and squared norms $\Gamma_p,\Gamma_\eta$ on the two continua. On a differential bin the squared coupling is its partial width. Strip off smooth incoming and outgoing phases using a diagonal unitary $B$, where $B_\chi^2=r_0$. A Robin leg of normal momentum $q$ contributes $e^{-i\arctan(\kappa/q)}$ to the pair phase, so the pair takes the product of two such factors. With these conventions the one-pole scattering matrix is

$$
 \mathcal S=B\left(I-\frac{vv^\dagger}{\Gamma/2-i\Delta}\right)B .
$$

Indeed the mode radiates into each channel in proportion to its coupling, with the same propagator as in $r$. The sign follows from the boundary calculation. Since $(vv^\dagger)^2=\Gamma vv^\dagger$, $\mathcal S^\dagger\mathcal S=I$. This includes incident time-reversed pairs. Here only $\chi$ is populated. The rotating amplitude equation below is the equivalent [temporal coupled-mode description](https://doi.org/10.1364/JOSAA.20.000569).

The elastic, bulk-pair and wall fractions of incident energy at fixed frequency are

$$
 R=\frac{\Delta^2+(\Gamma/2-\Gamma_\chi)^2}{\Delta^2+(\Gamma/2)^2},\qquad
 P=\frac{\Gamma_\chi\Gamma_p}{\Delta^2+(\Gamma/2)^2},\qquad
 H=\frac{\Gamma_\chi\Gamma_\eta}{\Delta^2+(\Gamma/2)^2}.
$$

These also give the three event probabilities in the single-quantum sector. Each pair shares the **full** incident energy. At fixed $\Gamma_p,\Gamma_\eta$, the largest $P$ is $\Gamma_p/(\Gamma_p+\Gamma_\eta)$, attained for $\Delta=0$ and $\Gamma_\chi=\Gamma_p+\Gamma_\eta$. This is critical coupling. For example, set $K=m$, choose $\epsilon=\Gamma_p/m$ small at fixed finite $\kappa/m$, and set $\lambda^2=4\epsilon m^3$, $b^2=32\pi\epsilon m^2$. Then $\Gamma_\chi:\Gamma_p:\Gamma_\eta=2:1:1$ and $(R,P,H)=(0,1/2,1/2)$ at line center. A freely prepared $S$ would have probabilities $(1/2,1/4,1/4)$ from its decay widths alone.

**Changing the direction law can change the yield.** Match at $h=0.1$ and then take $h=1$. Keep $K,g,b,\lambda$ fixed and adjust the bare mass to keep the line center at $m$. The [two computed widths](decay.csv) give $z=Z_1/Z_{0.1}\simeq0.0110605$. The new fractions at line center are

$$
 (R,P,H)=\frac{((1-z)^2,\,8z,\,8)}{(3+z)^2}
 \simeq(0.107870,\,0.009759,\,0.882371).
$$

The mean normal speed of the energy in pairs rises from 0.662 to 0.790 while the fraction converted into bulk pairs drops from 50% to below 1%. Comparing conditional angular distributions at equal yield requires separate tuning.

## What a pulse does to the energy budget

Freeze the background phases and widths across the packet. In the frame rotating at $m$, write $f(t)$ for the incoming envelope after the incident phase, $a(t)$ for the mode and strip the outgoing phases. The retarded pole gives

$$
 \dot a=-\tfrac{\Gamma}{2}a+\sqrt{\Gamma_\chi} f,\qquad
 I=|f|^2,\quad J_\chi=|f-\sqrt{\Gamma_\chi}a|^2,\quad
 J_p=\Gamma_p|a|^2,\quad J_\eta=\Gamma_\eta|a|^2 .
$$

With energy-flux normalization $U=|a|^2$ is stored energy per area. Direct differentiation gives the net flux into the face,

$$
 j=I-J_\chi-J_p=J_\eta+\dot U .
$$

The interference term in $J_\chi$ is essential. During release after turn-off, $j<0$ even as the wall continues to gain radiation. The local normal load from the asymptotic beams is $I+J_\chi+\bar\mu J_p$, with $\bar\mu$ the crossing-energy mean normal speed from [the decay law](decay.md). A moving shell would need separate accounting for storage, radiation, expansion work and the changing incident frequency. Two identical independent copies double the input of wall energy. A shared oscillator coupled to two gaps would change the channel matrix. In the single-face kinetic approximation, the outgoing energy distribution per unit time and area is $J_\chi\delta_1(d\mu)+J_p\rho_h(\mu)\,d\mu$. The atom at $\mu=1$ comes from the elastic field.

At the equal split above let $x=\Gamma t/2$, $X=\Gamma T/2$ for duration $T$. Set $F=\sqrt{2/\Gamma}\,f$, $A=a$ and normalize $\int|F|^2dx=1$. Then

$$
 A'=F-A,\qquad A(x)=\int_0^x e^{-(x-y)}F(y)\,dy .
$$

Per unit $x$, the elastic energy is $|F-A|^2=|A'|^2$, and the pair and heat energies are each $|A|^2/2$. After $X$, $A=A(X)e^{-(x-X)}$. Half of the remaining energy ultimately goes into elastic radiation and one quarter into each other channel. For a nearly monochromatic input the **inelastic envelope** has phase slope $2/\Gamma$ at resonance. This delay is twice the energy lifetime $1/\Gamma$.

A causal pulse cannot cancel the elastic field throughout any initial interval carrying energy. That would require $A'=0$ there with $A(0)=0$. For $F\sim c x^\nu$ at turn-on, $\nu\ge0$, $A\sim c x^{\nu+1}/(\nu+1)$. The specular precursor carries the leading input power while the pair and heat rates start two powers later. The nominal start time is shared. There is no additional fixed waiting time. This concerns the **envelope model**. A sharp wavefront at arbitrarily short times probes frequencies outside the pole approximation.

## How small can the precursor and all later elastic radiation be?

For a pulse supported on $[0,X]$, write $\mathcal R=\int_0^\infty |F-A|^2 dx$. Integrate the causal response over the full decay tail. Then

$$
 1-\mathcal R=\int_0^\infty |A|^2dx
 =\int_0^X\!\int_0^X F(x)^*\,\frac{e^{-|x-y|}}{2}\,F(y)\,dy\,dx .
$$

This kernel inverts $1-\partial_x^2$ with $u'(0)=u(0)$ and $u'(X)=-u(X)$. Its largest eigenvalue comes from the positive ground state $\cos[q(x-X/2)]$. Thus for **any** complex incident envelope in this matched model,

$$
 \boxed{\displaystyle \mathcal R\ \ge\ \frac{q^2}{1+q^2}},
 \qquad q\tan(qX/2)=1,\qquad 0<q<\pi/X .
$$

The truncated cosine attains the bound in square-integrable envelopes. Its abrupt edges would require additional bandwidth. The bound is asymptotic to $\pi^2/(X+2)^2$. For $\mathcal R\le0.01$ one needs $X\ge 2\sqrt{99}\arctan\sqrt{99}=29.2651457\ldots$. It bounds **total** elastic energy, leaving its distribution in time free.

For a scaled pulse $F(x)\propto w(x/X)$ with square-integrable first derivative after extension by zero, Parseval's identity gives a shape-dependent limit. The elastic power filter is $\xi^2/(1+\xi^2)$ at frequency $\xi$ conjugate to $x$. Rescaling and using dominated convergence gives

$$
 X^2\mathcal R \longrightarrow
 \frac{\int_0^1|w'|^2du}{\int_0^1|w|^2du}.
$$

## Two checks with finite pulses

Take $w(u)=\exp[4-1/(u(1-u))]$ on $0<u<1$ and zero outside. This smooth pulse has all derivatives zero at the edges. The [table](resonance.csv) includes the full release. Its delay is the centroid of the pair or heat power minus the incident centroid $X/2$, in units $2/\Gamma$.

| $X$ | Least elastic | Smooth pulse elastic | Pairs | Heat | Delay |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.630595 | 0.781077 | 0.109462 | 0.109462 | 0.5727 |
| 4 | 0.224755 | 0.405487 | 0.297257 | 0.297257 | 0.7288 |
| 16 | 0.029625 | 0.072098 | 0.463951 | 0.463951 | 0.9353 |
| 64 | 0.002261 | 0.005426 | 0.497287 | 0.497287 | 0.9946 |
| 256 | 0.000148 | 0.000344 | 0.499828 | 0.499828 | 0.9997 |

The predicted limit for $X^2\mathcal R$ is about 22.57472, compared with 22.55230 at $X=256$. A second pulse $w=\sin^4(\pi u)$ on the same interval gives $16\pi^2/7$. There is an exact check at every duration. Expand $8w=3-4\cos(2\pi u)+\cos(4\pi u)$, solve the first-order equation for each harmonic, then subtract the decaying initial value of the periodic solution. With $z=(2\pi/X)^2$ and $d=\sqrt{2/(35X)}\,12z^2/[(1+z)(1+4z)]$ this gives

$$
 A(X)=d(1-e^{-X}),\qquad
 \mathcal R=\frac{16z/(1+z)+4z/(1+4z)}{35}+d^2(1-e^{-X}).
$$

Run **python3 -IB resonance.py** with the standard library and both CSV files alongside. Pass a new file name to write the table. The [code](resonance.py) tests the complex scattering matrix, wall equations and instantaneous current balance. It also checks the change of yield using [the decay widths](decay.csv) and tests that truncated cosines attain the reflection bound at four durations. It advances the pulse and integrated fluxes by fourth-order Runge–Kutta and adds the exact tail. Across both shapes, doubling 4,096 to 8,192 steps changed fractions, stored energy or delay by less than $3\times10^{-13}$ in absolute units. The final energy imbalance was below $2\times10^{-14}$ and both exact sine checks agreed within $4\times10^{-15}$ in this run. These are numerical comparisons within the model.

## Scope of the match

The [earlier shell calculation](../HDBLAST_CROSSING_20261230/evolution.md) prescribed instantaneous reflection into chosen cones at every incidence. The steady equal split needs tuned rates, a nearly steady carrier close to $m$ and a local scattering time short compared with changes of geometry and drive. It predicts a continuous pair distribution in the flat patch and, for finite pulses, a separate radial elastic contribution. The incident luminosity alone gives neither the carrier detuning nor the phase history. A power table cannot specify this coherent response without more source information.

The pole calculation requires $\Gamma\ll m$, bandwidth small compared with $m$ and other scales of spectral variation, and negligible incoming daughters, stimulation, repeated encounters and recoil during scattering. A compact envelope is an idealization of this frequency window. Over a loading time the carrier drift should also be small compared with the linewidth, requiring $|\dot\omega|\ll\Gamma^2$ in the steady approximation. Time-resolved pair emission uses a coarse-grained continuum with effectively constant couplings across that window. Resolving the relative arrival times of the two quanta requires their full joint wave packet. Finite-volume spectra, gravitational evolution, thermalization and a microscopic realization of the required illumination remain separate questions.
