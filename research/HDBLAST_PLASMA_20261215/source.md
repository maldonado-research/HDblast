# When do freely emitted daughters fill the available lepton states?

**The first crowded modes carry very little energy.** In the fastest test the free lepton spectrum reaches unit occupation at $n\simeq0.000438$ after the switch. By $n=0.125$ its peak is about 66,000, yet only 0.048% of its energy exceeds the local Pauli capacity. By $n=12$ the excess reaches 80.4%. The slowest test also crosses unity but ends with an excess below one part per million.

The calculation reconstructs the daughters of the four [one-way decay histories](../HDBLAST_PORTAL_20261215/history.csv). It tests an additional hypothesis that each daughter streams freely forever. Such a gas would violate Fermi statistics in **all four** cases. The earlier total-energy calculation can still serve as a comparison with models that redistribute the daughter energy rapidly. These results give no measured temperature, thermalization rate or evidence of a higher-dimensional origin.

| Rest width / parent mass $\eta$ | First $f_H=1$ in $n$ | First $f_L=1$ in $n$ | Lepton energy excess at $n=12$ | Lepton number excess at $n=12$ |
|---|---|---|---|---|
| $10^{-10}$ | 0.31470–0.31486 | 0.59558–0.59641 | $9.03\times10^{-7}$ | $7.42\times10^{-5}$ |
| $10^{-8}$ | 0.0258990–0.0258997 | 0.0456823–0.0456845 | 0.7221 | 0.8302 |
| $10^{-6}$ | 0.00253201–0.00253203 | 0.00439367–0.00439370 | 0.8062 | 0.9199 |
| $10^{-4}$ | 0.000252627–0.000252628 | 0.000437643–0.000437645 | 0.8043 | 0.9219 |

The intervals bound the time when the **maximum over momentum** reaches one in the continuum model. Higgs bosons can exceed one. At one, the local stimulation factor $1+f_H$ doubles. That observation alone cannot establish an order-one change of the angle-integrated rate. A lepton occupation above one is forbidden. The fractions in the table are computed from the continued free solution even after that solution becomes unphysical.

## Source and boost

Let $m$ be the scalar mass and measure energies and momenta in units of $m$. Set $\Gamma_0=g m$, $g=5.1\times10^{-7}$, $\rho_0=3M_{\rm Pl}^2\Gamma_0^2$ with the reduced Planck mass. Use $n=\ln a$ from $a=1$, $q=H/\Gamma_0$ and $q_i=20$. Write $J=a^3\rho_\phi/\rho_0$, $W=a^4\rho_h/\rho_0$, $J_0=q_i^2-W$. Initially the gas and visible sector are empty. The physical parent mass is $\mu m$, $\mu=0.01$, with $\kappa=\sqrt{1-4\mu^2}$. Adopt the [empty incoming shell prescription](../HDBLAST_PORTAL_20261215/theorem.md) for $4N=640$ parent states, where

$$
\beta=\frac{24\pi^2}{N}\left(\frac{g M_{\rm Pl}}{m}\right)^2,\qquad
\tau=\frac{\beta J}{\kappa^2 a^3 q},\qquad
s=1-e^{-\tau},\qquad
J'=-\frac{\kappa^3 a^3 s}{\beta}.
$$

This diagnostic assigns an independent rest width to each parent. The [flavour calculation](../HDBLAST_PORTAL_20261215/flavor.md) explains why an exactly degenerate shared portal need not provide these widths. For each decay take one massless lepton and one massless Higgs daughter, emitted isotropically in the parent rest frame after spin averaging. Split each spectrum evenly over $d_L=12$ states (three flavours, two doublet components and their antiparticles) or $d_H=4$ states (two complex components and their antiparticles). Ignore all daughter blocking, stimulation, inverse reactions, masses and rescattering.

A parent born at $u$ has energy $1/2$ then. Its comoving momentum and the comoving number born per $du$ in units of $\rho_0/m$ are $P=\kappa e^u/2$ and $B(u)=-2J'(u)$. At $v\ge u$ the physical energy, decay hazard per $dv$ and survival are

$$
E(v,u)=\sqrt{\mu^2+P^2 e^{-2v}},\qquad
\lambda(v,u)=\frac{C}{q(v)E(v,u)},\qquad C=\frac{\eta\mu^2}{g},\qquad
D(v,u)=\exp\left[-\int_u^v\lambda(z,u)\,dz\right].
$$

The boost gives a uniform distribution in comoving daughter momentum $k=(e^v E+P\cos\theta)/2$ between $k_\pm=(e^v E\pm P)/2$, of width $P$. The other daughter has the same marginal distribution. Thus for either species the comoving number per $dk$ in the above units is

$$
G(k,n)=\int_0^n dv\int_0^v du\,
\frac{B(u)\lambda(v,u)D(v,u)}{P}\,
\mathbf{1}_{k_-\le k\le k_+}.
$$

Equating $(\rho_0/m)G\,dk$ to $d m^3 k^2 f_d\,dk/(2\pi^2)$ gives

$$
f_d(k,n)=\frac{N\beta}{4d\,k^2}G(k,n),\qquad f_H=3f_L.
$$

The $k^{-2}$ phase-space factor makes the soft end important even though emission is uniform in $k$. At birth the lower endpoint is about $10^{-4}$ times the upper endpoint. Each fixed comoving mode accumulates daughters monotonically. Equal sharing gives the smallest possible maximum occupation across the states at that momentum. Even arbitrary redistribution among the 12 lepton states at fixed momentum cannot fix an average above one.

## Bounding the first crossing without a momentum grid

For $0<n\le0.8$ set

$$
j=J_0-\frac{\kappa^3(e^{3n}-1)}{3\beta},\qquad
Q_-=\sqrt{j+We^{-n}},\qquad
s_-=1-\exp\left[-\frac{\beta j e^{-3n/2}}{\kappa^2q_i}\right].
$$

The source has $s\le1$, so $J(v)\ge j>0$ for $0\le v\le n$. The scalar and hidden components alone give a lower bound on $q$, while nonnegative pressure gives an upper bound. Thus $Q_- e^{-3v/2}\le q(v)\le q_i e^{-3v/2}$ and $s(v)\ge s_-$. With

$$
R(x)=\sqrt{1+4\mu^2(e^{2x}-1)},\qquad
E(v,u)=\tfrac12 e^{u-v} R(v-u),
$$

we have $1\le R(v-u)\le R(n)$ and $D\ge D_-=\exp[-2 C n e^{5n/2}/Q_-]$.

Define $c_\pm=(1\pm\kappa)/4$, $h(x)=(R(x)+\kappa)/(1+\kappa)$ and $t=\ln(k/c_-)$. Then $k_+=c_+e^u h(v-u)\ge c_+$ and $k_-=c_-e^{2v-u}/h(v-u)$. At $k\le c_+$, the whole region $2v-u\le t$ in the time triangle contributes. At every $k$, a necessary condition for a contribution is $2v-u\le t+\ln h(n)$.

After extracting the bounded factors, change variables to $w=2v-u$. Since $0\le u\le\min(w,2n-w)$ and $dv=dw/2$ at fixed $u$, the remaining shape is

$$
I_n(t)=e^{-2t}\int_{0\le u\le v\le n,\ 2v-u\le t} e^{u+5v/2}\,du\,dv
      = e^{-2t}\int_0^{\min(t,2n)} \phi_n(w)\,dw,
$$

$$
\phi_n(w)=\frac{e^{5w/4}}{9/2}
\left[\exp\left(\frac94\min(w,2n-w)\right)-1\right].
$$

Use $I_n=0$ for $t<0$. Its maximum occurs at the unique root $t_*\in(n,2n)$ of $\phi_n(t_*)=2\int_0^{t_*}\phi_n(w)\,dw$. Indeed $\phi_n'\ge(7/2)\phi_n$ below $n$, so the difference of the two sides grows from zero. Above $n$ and below $2n$, $\phi_n$ decreases strictly to zero and the integral grows. For $t>2n$ only the decreasing exponential remains.

For the lower bound choose $k=c_-e^{t_*}<c_+$, which holds because $2n<\ln(c_+/c_-)$. For the upper bound shift $t$ to $t+\ln h(n)$, incurring the factor $h(n)^2$ in front of the shape. With $F=2N\kappa^2 C/(d q_i c_-^2)$ this gives

$$
\boxed{
F I_n(t_*)\,\frac{s_- D_-}{R(n)}
\ \le\ \max_k f_d(k,n)\ \le\
F I_n(t_*)\,\frac{q_i h(n)^2}{Q_-}.
}
$$

As $n\to0$, the triangle has area $n^2/2$ and $I_n(t_*)\sim n^2/2$ by comparison with $I_n(2n)$. Keeping the initial filling $s(0)$ in the integrand gives $\max f_d\sim F s(0)n^2/2$. This explains the approximate $\eta^{-1/2}$ crossing-time scaling at the faster rates.

The code finds an earlier time with the upper bound below one and a later time with the lower bound above one. Monotonicity of the free peak brackets its first crossing. The integral uses elementary exponentials, checked by independent quadrature at both endpoints. Numerical roots are widened by a relative $10^{-7}$ and both inequalities are rechecked with a $10^{-8}$ margin. These floating-point evaluations are conditional on the continuum sweep. In the fastest case the first Higgs crossing is only about four scalar periods after the switch, using $n/(2\pi q_i g)$ at nearly constant $H$. Finite production duration and the choice of initial state could move this time substantially.

## Energy and number that exceed local capacity

For $\ell=3$ (energy) or $2$ (number) report

$$
X_\ell=\frac{\int_0^\infty k^\ell [f_L(k)-1]_+\,dk}
             {\int_0^\infty k^\ell f_L(k)\,dk}.
$$

These are the positive excesses over unit filling. They exclude the allowed portion in crowded modes. Each is a lower bound on the respective fraction that must leave its original modes or be prevented from entering them if the result is to respect exclusion. Under the assumed symmetric angular distribution leptons carry half the total emitted energy, so the energy excess relative to all daughters is $X_3/2$. Redistribution can conserve the full energy. Simply clipping $f_L$ would violate the original energy budget.

For a discrete time quadrature each event of weight $b$ contributes $b/P$ throughout its angular interval. Sort all endpoints from high to low and add contributions at $k_+$, subtracting them at $k_-$. This yields a constant $G=z$ between successive endpoints $l,r$. With $c=N\beta/48$, the overfilled portion ends at $y=\min(r,\max(l,\sqrt{cz}))$. The excess in units of $G$ integrated over this interval is

$$
\Delta N=z(y-l)-\frac{y^3-l^3}{3c},\qquad
\Delta E=z\frac{y^2-l^2}{2}-\frac{y^4-l^4}{4c}.
$$

The angular integrals therefore need no histogram or low-momentum cutoff. The code checks the full number and energy against $\sum b$ and $\sum b(k_++k_-)/2$ to relative tolerance $10^{-10}$ for each species.

## Reproduction and numerical scope

Run `python3 -I -B source.py` from this study directory to check [56 snapshots](source.csv), or add `--write` to regenerate them. Keep the two preceding study directories alongside this one. The code uses NumPy and SciPy.

* The [late sweep table](../HDBLAST_SEQUENCE_20261215/late.csv) supplies $\beta$ and $W$ from case `0-16384`, stretch 1, start 20, model `sweep` and charge `q0=0.333333333333`. The [portal histories](../HDBLAST_PORTAL_20261215/history.csv) provide 97 vacuum samples per rate. In their convention $Y=B_\nu W/\mathrm{excess}$ is nonhidden comoving energy in units of $\rho_0$, $B_\nu=(4/7)10.75(10.75/106.75)^{1/3}$. A spline of $\ln(Y+W)$ gives $q=e^{-2n}\sqrt{Y+W}$. The code integrates $\ln J$ by DOP853. It verifies $J(5)<10^{-60}$ before omitting later births. Their contribution to the visible comoving energy through $n=12$ is at most $e^{12}J(5)$ because each parent's physical energy stays at or below $1/2$.
* Use composite four-point Gauss integration in each time variable, restricting the first decay panel to times after birth. The optical depth uses the integrated Legendre interpolant of the hazard as in the [independent portal solver](../HDBLAST_PORTAL_20261215/check.py). Refinement uses 8, 16 and 32 panels per e-fold with cubic, quintic and quintic background splines. The last two resolutions differ by at most 0.89% in peak occupation, $4.0\times10^{-5}$ in $X_3$ and $1.7\times10^{-5}$ in $X_2$. Total reconstructed daughter energy agrees with the earlier visible energy to relative $5.1\times10^{-5}$. These comparisons measure numerical sensitivity on the supplied background. They give no bound on the model error.
* `first_H_lower` through `first_L_upper` repeat the early continuum brackets for each rate. `peak_L` and `peak_H` come from the discrete quadrature, whose sharp endpoints make the peaks more sensitive to resolution. `energy_excess_L` and `number_excess_L` are $X_3$ and $X_2$. `visible` is the prior visible share of nonhidden energy, and `heat_rel` is reconstructed energy divided by the prior visible energy minus one. The three change columns give the absolute relative peak change and absolute changes in the two excess fractions from 16 to 32 panels per e-fold.
