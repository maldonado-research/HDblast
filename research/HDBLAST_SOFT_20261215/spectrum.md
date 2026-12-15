# Why the occupation rises as the energy falls

[Study guide](README.md) · [Calculation](spectrum.py) · [Independent check](audit.md) · [Spectrum](spectrum.csv) · [Integrals](soft.csv)

For a continuous range of momenta in this finite-time model, some states are above unit occupation at **every positive readout time** through the four horizons studied. For the three windows below, the number per state grows as $1/k$ at low comoving momentum $k$. But the number below a small cutoff $K$ decreases as $K^2$ and the corresponding scalar energy as $K^3$. The criterion “first mode to reach one” therefore depends critically on the infrared domain.

This is a statement about the leading bare-particle calculation. At large occupation the omitted Bose feedback can matter. A finite volume, a different initial preparation, changed dispersion or a different definition of measured particles may alter the low-momentum behavior.

## 1. From one parent to a spectrum

Use the [finite-time model](../HDBLAST_PLASMA_20261215/duration.md) with independent, unpolarized parent fermions. Each produces a massless lepton and a massless conformally coupled scalar in the first nonzero order in the Yukawa coupling. No inverse reactions, rescattering, stimulation, daughter blocking or backreaction enter this experiment. At birth $z=\ln a$ the parent has comoving momentum $P=p_* e^z$ in units of the oscillating field mass $m$, with $p_*=\kappa/2$, $\kappa=\sqrt{1-4\mu^2}$ and $\mu=0.01$. Take $a=1$ initially and fill all 640 parent states on each crossing shell. The initial daughters are absent. The four scalar states share the yield equally.

Write $v=\ln a$, $T$ for its final value, $q=H/(gm)$ with $g=5.1\times10^{-7}$ and $q_i=20$. In the numerical examples prescribe $q=q_i e^{-3v/2}$ and use the dimensionless conformal time after birth

$$
 t=\frac{2(e^{v/2}-e^{z/2})}{g q_i},\qquad
 L=t(T),\qquad r=t/L\in[0,1].
$$

The [broader bounds](bounds.md) allow a range of backgrounds. For the calculation compare a constant window, a smooth taper and a sign reversal in the amplitude,

$$
 w_{\rm box}=1,\qquad w_{\rm Hann}=\sin^2(\pi r),\qquad
 w_{\rm odd}=\sin^2(\pi r)\sin(2\pi r).
$$

These windows refer to a chosen observation time. Varying that time defines separate experiments. The box has a divergent high-frequency energy integral. Even smooth windows stretched over the full available age require [care with the youngest births](window.md). We integrate only over the stated finite band here.

At parent energy $\Omega=\sqrt{P^2+\mu^2 a^2}$ write $b_\pm=\sqrt{1\pm P/\Omega}$, $\phi(t)=\int_0^t(\Omega-P)\,ds$ and

$$
 F_\pm(\sigma,z)=\int_0^L w(r)b_\pm(t)e^{i\phi(t)-i\sigma t}\,dt .
$$

For $0<k<P$ parametrize the lepton momentum $y=P+ku$, $-1\le u\le1$. With $d=k^2(1-u^2)/(4P)$ the [two helicity weights](window.md) yield the exact expression within this model,

$$
 Z(k)\equiv k f_H(k)=\frac{160\eta}{\pi}\int_0^T P^2 dz\int_{-1}^1 du
 \left[(P+ku-d)|F_-(k(1+u),z)|^2+d|F_+(k(1+u),z)|^2\right].
$$

Here $\eta$ is parent rest width divided by parent mass. The factor uses $640/4$ states, parent measure $P^3 dz$, probability factor $\eta/(\pi P)$ and $dy=k\,du$. Division by $k^2$ to obtain occupation leaves a $1/k$ factor in $f_H$.

## 2. Expansion at zero momentum

The finite integration ranges and bounded envelopes permit differentiation under both integrals. Put $A_z=F_-(0,z)$ and $D_z=-i\int_0^L t\,w(r)b_-(t)e^{i\phi(t)}dt$. Since the linear term in $ku$ integrates to zero,

$$
 Z(k)=A+B k+O(k^2),\qquad
 A=\frac{320\eta}{\pi}\int_0^T P^3|A_z|^2 dz,\qquad
 B=\frac{640\eta}{\pi}\int_0^T P^3\mathrm{Re}(\overline A_z D_z)\,dz .
$$

The constant $A$ here is specific to the chosen window. The upper envelope in [the bounds](bounds.md) has its own coefficient. To see why $A>0$ for each example at any fixed $T>0$, consider births approaching $T$. Then $A_z=L\sqrt{1-\kappa}\int w(r)dr+O(L^2)$, nonzero for the box and Hann weights. For the odd weight the leading term vanishes. The next coefficient of $L^2$ has nonzero imaginary part $\sqrt{1-\kappa}(\Omega_{\rm birth}-P)\int_0^1 r w_{\rm odd}(r)dr$ in the limit $z\to T$. The last integral is $-3/(16\pi)$. Thus a positive-measure interval of young births makes a strictly positive contribution in each case. Reducing their amplitude by any strictly positive age factor preserves positivity.

For $C=\rho_0/m^4=160\beta/(8\pi^2)$ and $\nu=4/(2\pi^2 C)$, the scalar count and energy in the [comoving units](bounds.md) satisfy

$$
 N_H(<K)=\nu\int_0^K k Z(k)\,dk=\nu A K^2/2+O(K^3),\qquad
 E_H(<K)=\nu\int_0^K k^2 Z(k)\,dk=\nu A K^3/3+O(K^4).
$$

Energy per log momentum therefore falls as $k^3$. The divergent occupation has no finite point mass at zero.

## 3. There is only one crossing in momentum

Let $c_-=(1-\kappa)/4$. The [earlier estimate](../HDBLAST_PLASMA_20261215/duration.md) strictly bounds $f_H<1$ for $k\ge c_-$ through each horizon. A derivative bound on $0\le k\le c_-$ closes the other side. It applies even to birth-dependent envelopes of magnitude at most one that are independent of the daughter momenta. Keep the same angle-independent parent fractions, at most full filling, and $q\ge Qe^{-3v/2}$ from [bounds.md](bounds.md).

Set $I_\pm(z)=\int_0^L b_\pm(t)\,dt$. Then $I_+\le R I_-$ with $R=1/\mu$, since $(\Omega+P)/(a\mu)\le R$. In the double integral for a squared amplitude the phase derivative contributes $(1+u)|t-t'|$. For any positive measure of mass $I$ on $[0,L]$, the integral of $|t-t'|$ against two copies is at most $I^2L/2$. For the normalized measure it equals $2\int_0^L F(t)(1-F(t))dt$ with $F$ its cumulative distribution.

Write $L_m=2(e^{T/2}-1)/(gQ)$. Since $b_-\le a\mu/(\sqrt2 P)$, the [envelope coefficient](bounds.md) $A_{\rm env}$ gives

$$
 \frac{320\eta}{\pi}\int_0^T P^3 I_-^2\,dz\le A_{\rm env}/\kappa .
$$

Bound the derivatives of $P+ku-d$ and $d$ by $1+c_-/(2p_*)$ and $c_-/(2p_*)$. For the phase part take the maximum of the weights and use the angular average of $1+u$, which is one. This gives

$$
 |Z'(k)|\le \frac{A_{\rm env}}{\kappa}\left[
 \frac{1+c_-/(2p_*)}{p_*}+\frac{R^2 c_-}{2p_*^2}
 +\frac{L_m}{2}\left(1+\frac{c_-}{p_*}+\frac{R^2c_-^2}{4p_*^2}\right)\right].
$$

The [four bounds](bounds.csv) are below 0.852, 0.00192, 0.000017 and 0.000000203, respectively. Hence $Z(k)-k$ is strictly decreasing. For $A>0$ there is exactly one $k_\times$ with $f_H=1$, and all $0<k<k_\times$ have $f_H>1$. If the soft coefficient vanishes there is no positive crossing. This proves uniqueness in momentum at a given readout. It does not imply monotone evolution in time.

## 4. Results and numerical checks

| $\eta$ | $T$ | $k_\times/c_-$, box | Hann | Odd | Hann $k_\times/(aH/m)$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-10}$ | 0.31486 | 0.50891 | 0.17904 | 0.03250 | 1.0274 |
| $10^{-8}$ | 0.0258997 | 0.02984 | 0.007475 | $4.4270\times10^{-6}$ | 0.03712 |
| $10^{-6}$ | 0.00253203 | 0.002661 | 0.0006654 | $3.5635\times10^{-9}$ | 0.003266 |
| $10^{-4}$ | 0.000252628 | 0.0002631 | 0.00006577 | $3.4875\times10^{-12}$ | 0.0003225 |

The times are inherited from the [free on-shell deadlines](../HDBLAST_PLASMA_20261215/duration.csv), so the rows change both width and elapsed time. At the shortest horizon the Hann result puts only about $2.84\times10^{-13}$ of the **soft scalar energy** below the crossing. The remaining soft energy is carried by more weakly occupied modes. This fraction is distinct from the fraction of the initial nonhidden energy.

Run **python3 -I -B spectrum.py** to compare both tables. The script uses Gauss–Legendre nodes in birth time, conformal fraction and lepton angle. It integrates the phase by an antiderivative of the interpolating polynomial and computes the gap by rationalizing $\Omega-P$. The root is found in log momentum. Comoving energy and count use an additional 28-point quadrature. Results at orders 16 and 24 of the underlying spectrum agree within $10^{-8}$ relative on all saved values. A [two-time calculation](audit.md) instead integrates angles first. The thresholds diagnose sensitivity of the leading expansion, which lacks the next orders precisely where occupation is large.

* [spectrum.csv](spectrum.csv) gives $\eta$, window, $k/c_-$ and $Z(k)$. The first row per profile contains the analytic continuation to zero. The last sample at $2c_-$ is an additional check.
* [soft.csv](soft.csv) gives $\eta$, window, $T$, $A,B$, $k_\times/c_-$, $k_\times/(aH/m)$, scalar count and energy below $c_-$, this energy divided by the initial nonhidden energy, the fractions of the soft count and energy below $k_\times$ and the fraction of soft scalar energy below $aH/m$.
