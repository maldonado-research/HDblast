# Energy in the outgoing pairs from one finite Sauter pulse

Consider a prescribed electric field in flat spacetime. With the inputs below, the outgoing particles carry **more than the peak electric field energy density** for every dimensionless duration $T\ge19.02$. At **every** $T>0$ they carry more than **3.06 times** the integrated loss of the specified reference conductor. These are one-sided bounds. The first duration is sufficient, with no claim that it is the earliest crossing.

The field is maintained by an external source. Peak stored energy is not a bound on how much work that source can do. The calculation gives a consistency test for a proposed energy supply. No dynamical source, returning signal, plasma, expansion, or thermalization is included.

## Pulse and particle definition

Use natural units and a spatially homogeneous electric field
$$
E(t)=E_0\,\mathrm{sech}^2(t/\tau),\qquad
\Omega=\sqrt{qE_0},\quad T=\tau\Omega,\quad
q=0.303,\quad 0.286\le\mu=m/\Omega\le0.287 .
$$
Take a single Dirac species in the incoming vacuum, no magnetic field and no collisions or feedback. Measure the final free particle energy above the outgoing vacuum after the field has vanished asymptotically. The canonical momenta are $k=p_z/\Omega$ and $u=p_\perp/\Omega$. Choose the potential so that the kinetic longitudinal momentum in these units goes from $k-T$ to $k+T$. Write
$$
m_\perp=\sqrt{\mu^2+u^2},\quad
w_\pm=\sqrt{m_\perp^2+(k\pm T)^2},\quad
D_\pm=T^2\pm T(w_+-w_-)/2 .
$$
The per-spin in-to-out transition probability and normalized energy density are
$$
f=\frac{\sinh(\pi D_+)\sinh(\pi D_-)}
        {\sinh(\pi T w_+)\sinh(\pi T w_-)},\qquad
R=\frac{\rho_{\rm out}}{E_0^2/2}
=\frac{2q^2}{\pi^2}\int_0^\infty u\,du\int_{-\infty}^{\infty}dk\ w_+ f.
$$
The coefficient counts two spin states and both charges. Each pair at opposite canonical momenta has energy $2\Omega w_+$. The measure for one spin is $\Omega^3 u\,du\,dk/(4\pi^2)$. Only the free asymptotic occupation is used. There is no choice of an instantaneous pair number inside the pulse.

## Derivation of the spectrum

With $s=\Omega t$ and $p=k+T\tanh(s/T)$, the longitudinal Dirac matrix and the transverse mass operator anticommute and square to $1$ and $m_\perp^2$ respectively. A constant change of basis gives two copies of
$$
i\partial_s\psi=\begin{pmatrix}p&m_\perp\\m_\perp&-p\end{pmatrix}\psi .
$$
The upper component satisfies $\psi_1''+(p^2+m_\perp^2+ip')\psi_1=0$. Put $z=(1+\tanh(s/T))/2$. Then $dz/ds=2z(1-z)/T$. Substituting the incoming positive-frequency solution
$$
\psi_1=C_i z^{-iTw_-/2}(1-z)^{iTw_+/2}
\,{}_2F_1(a,b;c;z),\qquad
a=-iD_-,\quad b=1+iD_+,\quad c=1-iTw_-
$$
reduces the equation to the Gauss hypergeometric equation. Here $C_i^2=(w_-+k-T)/(2w_-)$ is the incoming upper-component weight. The outgoing negative-frequency component has upper-component weight $C_f^2=(w_+-k-T)/(2w_+)$.

The [hypergeometric connection formula](https://dlmf.nist.gov/15.10.E21) gives the negative-frequency coefficient in that normalized basis, up to phase,
$$
\frac{C_i}{C_f}
\frac{\Gamma(1-iTw_-)\Gamma(iTw_+)}
     {\Gamma(-iD_-)\Gamma(1+iD_+)}.
$$
Use $|\Gamma(ix)|^2=\pi/(x\sinh\pi x)$ and $\Gamma(1+ix)=ix\Gamma(ix)$. The factors outside the hyperbolic functions cancel since
$(w_-+k-T)/(w_+-k-T)=D_+/D_-$, from $w_\pm^2-(k\pm T)^2=m_\perp^2$.
Taking the modulus squared gives $f$. Unitarity of the two-state evolution makes the reverse transition equally probable, as needed for creation from the incoming vacuum.

## Broad pulses

Keep only $|k|<T$, set $x=|k|/T$ and put $d=1-x^2$. The elementary inequality $\sqrt{h^2+b^2}\le h+b^2/(2h)$ for $h>0$ gives
$$
T(w_++w_--2T)\le(\mu^2+u^2)/d .
$$
Also $|w_+-w_-|\le2|k|$ by the unit Lipschitz bound for $\sqrt{m_\perp^2+p^2}$ and its evenness. Expanding the four hyperbolic sines in exponentials, the two factors $1-e^{-2\pi T w_\pm}$ in the denominator are at most one. The product of the corresponding numerator factors is smallest at the largest allowed $|w_+-w_-|$, since $D_++D_-=2T^2$. Thus
$$
f\ge \exp[-\pi(\mu^2+u^2)/d]\,H_T(x),\qquad
H_T(x)=(1-e^{-2\pi T^2(1-x)})(1-e^{-2\pi T^2(1+x)}).
$$

Because $f$ is even in $k$, one may replace $w_+$ by $(w_++w_-)/2\ge T$ on this symmetric band. Integrating $u$ exactly in the lower bound gives
$$
R\ \ge\ \frac{2q^2 T^2}{\pi^3}
\int_0^1 H_T(x)\,g(1-x^2)\,dx,\qquad
g(d)=d\exp[-\pi(0.287)^2/d].
$$
With $c_0=\pi(0.287)^2$, $g''(d)=c_0^2 e^{-c_0/d}/d^3>0$. On any band $[l,r]$, $H_T$ decreases in $x$ and increases in $T$. For $T\ge T_0$, Jensen's inequality therefore bounds the contribution below by
$$
(r-l)H_{T_0}(r)\,
g\!\left(1-\frac{l^2+lr+r^2}{3}\right).
$$
Summing over the 19 bands $[i/20,(i+1)/20]$ for $i=0,\ldots,18$ discards only nonnegative terms. The rational checks yield the following strict lower bounds.

| Range | Lower bound on $R$ |
|---|---:|
| $T\ge0.7$ | $0.00221\,T^2$ |
| $T\ge19.02$ | $0.002765\,T^2$ |

At $T=19.02$ the second bound is $1.000267506$. It increases thereafter.

## Short pulses

The previous band misses much of the short-pulse spectrum. Instead use spherical momentum coordinates $r=T\sqrt{k^2+u^2}$ and $\xi=k/\sqrt{k^2+u^2}$. Then $u\,du\,dk=r^2dr\,d\xi/T^3$. By convexity and the root mean square bound,
$$
r\le T(w_++w_-)/2\le\sqrt{r^2+\mu^2T^2+T^4}.
$$
The difference of squares gives $|w_+-w_-|/(2T)=2|k|/(w_++w_-)\le|\xi|$ away from zero momentum. From $\sinh y\ge y$ and $\sinh y\le e^y/2$ for $y\ge0$,
$$
f\ge 4\pi^2T^4(1-\xi^2)
    \exp[-2\pi\sqrt{r^2+\mu^2T^2+T^4}].
$$
Use the evenness of $f$ again and integrate $\xi$ from $-1$ to $1$. With $b^2=\mu^2T^2+T^4$ and $z=2\pi b$, the result is
$$
R\ \ge\ \frac{32q^2}{3}\int_0^\infty
r^3 e^{-2\pi\sqrt{r^2+b^2}}\,dr
=\frac{4q^2}{\pi^4}e^{-z}(1+z+z^2/3).
$$
The equality follows by substituting $\sqrt{r^2+b^2}$. The last expression decreases with $z$. For $0<T\le0.7$, $z<3.328$ and **$R>0.00108$**. This short-duration result assumes the continuum Dirac theory at all momenta. A physical ultraviolet cutoff would need a new calculation.

## Comparison with a reference conductor

For constant physical conductivity $\sigma=\nu/(La)$ with fixed $La$, the normalized integrated loss is
$$
R_{\rm Ohm}=\frac{\int_{-\infty}^{\infty}\sigma E(t)^2dt}{E_0^2/2}
=\frac{8\nu T}{3La\Omega} .
$$
Here $\int_{-\infty}^{\infty}\mathrm{sech}^4 v\,dv=4/3$. If the conductivity varies, the same upper bound follows using a uniform upper limit on $\sigma$.

For $\nu\le400000$, $La\ge 4.69(50\times10^{-6}/1.973269804\times10^{-16})$ GeV$^{-1}$ and $\Omega\ge1/560$ GeV, the maximum reference loss has $R_{\rm Ohm}<0.000503\,T$. Below the matching duration use $R/T>0.00108/0.7$. Above it use $R/T>0.00221(0.7)$. Both exceed $3.06(0.000503)$. Thus **$R>3.06 R_{\rm Ohm}$ for every $T>0$**. This compares two energy calculations on the same externally specified pulse. It does not derive a conductivity or evolve the field under the induced current.

## Numerical certificate

Run `python -I -B bound.py` beside this file. [The script](bound.py) uses exact fractions and $3.1415926<\pi<3.1415927$. For $y\ge0$, the order-21 Taylor polynomial of $e^{-y}$ gives a lower bound by the sign of the remainder. For $1-e^{-y}$ use $1-1/P_{12}(y)$ as a lower bound, where $P_{12}$ is the order-12 Taylor polynomial of $e^y$. All thresholds are checked before converting the output to display decimals. The certificate establishes the inequalities given the spectrum and model assumptions.
