# A count deficit even with stimulated emission

[Study](README.md) · [Model](optical.md) · [Exact comparisons](count.py) · [Thermal target and spectral inequality](../HDBLAST_KINETICS_20261215/count.md)

Does moving first collisions to lower energies give enough particles for an ideal thermal spectrum? The answer is **no** for the following class, even if all processed particles can redistribute their energy freely. Allow any fixed parent occupation $0.01\le P\le1$, with the initial conditions, angular law, expansion and collision sink of the [feedback model](optical.md). Set $G=1-\ell+\chi h(1-\ell/P)$ for any Borel function $0\le\chi(t,k)\le1$. This includes full stimulation and the occupation test. The separately weighted transition test is outside this result.

At **every** $0<t=\log a\le T=0.001$ let the processed pool retain energy $B$ and contain at most $D$ particles in the dimensionless units of the model. This allows number-conserving redistribution among them. The comparison gas is massless, with 28 bosonic and 90 fermionic states and zero chemical potentials, at that same energy.

| Multiplier of bare supply | Thermal count divided by $D$ | Minimum fraction of energy to reassign between momenta |
|---|---:|---:|
| $G$ | >2.26 | >33.2% |
| $G/\langle G\rangle$ | >2.01 | >27.8% |

Here $\langle\cdot\rangle$ averages over scalar birth momentum with weight $w_H(y)dy$. The second row holds the net energy supply fixed. These bounds need no numerical solution. Particle production after the first collision, a different state content or a chemical potential could change the answer.

## 1. Two estimates on the waiting population

Use the constants of [the optical depth argument](optical.md). We need $M_1\le vt$ and $N\ge 4Cc_0t^2$, where $M_1$ is the first inverse moment and $N$ the waiting count.

**Fixed bare rate.** The upper bound on $G$ and the lower bound on its central band in §§1–4 of that argument hold unchanged if $h$ in the factor is multiplied by $\chi$. Take $v=0.000426$. For a particle at momentum $k$, keep the survival factor $e^{-Z(t)/k}$ as a lower bound throughout its source integral. In the central band the source is at least 0.999 times the classical one. The two marginal weights there sum to at least four. Since $Z(t)\le Z_m=K_+vT^2/2$,
$$
 \frac{N(t)}{4Ct^2}\ge 2(1-2T)\,0.999
 \int_{0.01}^{0.49} e^{-Z(t)/k}\,dk
 \ge 2(1-2T)\,0.999(0.48-4Z_m)>0.94 .
$$
We used $e^{-z}\ge1-z$ and $\log 49<4$. Set $c_0=0.94$.

For context, $\langle h\rangle\le20\beta_+M_1/(W_0 L_0)$ since the scalar contribution to $M_1$ integrates $kh/(10\beta)$. Thus the total net visible energy $V$ obeys
$$
 V(T)\le CT^2\left(1+\frac{40\beta_+ vT}{3W_0L_0}\right)<1.337 CT^2
$$
by integrating $V'=2Ct\langle G\rangle$. For $\chi=1$ the [processed energy gain](optical.md) exceeds 2.5 at $T$, so the processed **fraction** $B/V$ increases by a factor exceeding 1.86.

**Fixed net supply.** First clip $\ell$ to $[0,0.01]$ and $h$ to nonnegative values in $G$. As in [§1](optical.md), use nonnegative densities in the loss coefficient. Then $G\ge0.99$ and the normalized multiplier lies between zero and $(1+h)/0.99$ for nonnegative $h$. The bounded-history construction applies with a denominator separated from zero. Sources preserve positivity and the exponential estimate for $1+h$ holds with $E/0.99$ in place of $E$.

To see that clipping is inactive, separate two kinds of lepton momentum $p$.

* For $p\le0.4$, every scalar partner has $k\ge0.1$. Use $w_L(pe^{-u})\le2(p-L)/W^2$ on the birth band and $(p-L)/p^2\le1/(4L)$. Integration gives
$$
 \ell(t,p)\le\frac{40\beta_+}{12}\frac{CT^2}{0.99 L_0 W_0^2}
 \exp\left(\frac{ET^2}{0.99(0.1)^2}\right)<0.000265 .
$$
* For $p\ge0.4$, let $I$ be its allowed birth times up to $t$. The scalar partner $k(u)=e^u/2-p$ sweeps forward with derivative at least $1/2$. At each fixed $k$, bound the scalar density at the sampled time by the integral of its nonnegative source up to $T$. The total scalar count injected is at most $2CT^2$ by normalization. Changing variables once along the sweep gives
$$
 \int_I h(u,k(u))\,du\le\frac{20\beta_+}{L_0^2}\,2CT^2<15.69,
 \qquad
 \ell(t,p)\le\frac{40\beta_+}{12(0.4)^2}\frac{8CT}{0.99 W_0}(T+15.69)<0.0052 .
$$
The same estimates hold up to any earlier endpoint. The exponential bound permits continuation for the clipped system. Both clips are therefore inactive.

Divide the two positive source terms of the inverse moment estimate in [§2](optical.md) by 0.99 and leave collision losses unchanged. This gives $v=0.000432$ as a valid upper slope. Exact net count balance now gives
$$
 N(t)=8C\int_0^t u e^{-u}\,du-D(t)
 \ge 4Ct^2\left(1-T-\frac{K_+v^2 T}{12C}\right)>0.824\,(4C)t^2,
$$
since $D'=K M_1^2\le K_+ v^2t^2$. Set $c_0=0.824$.

## 2. The earliest possible collisions minimize the energy cost

At time $u$, $B'=NZ'$ and $D'=M_1Z'$. The two estimates imply
$$
 B'\ge (4Cc_0/v)\,uD',\qquad 0\le D'\le K_+ v^2u^2 .
$$
For fixed $D(t)>0$ define $\sigma=(3D(t)/(K_+v^2))^{1/3}\le t$. The profile $q(u)=K_+v^2u^2$ up to $\sigma$ and zero later has the same integral as $D'$. Since $(u-\sigma)(D'-q)\ge0$ pointwise, integrating gives $\int_0^t u D'\,du\ge 3\sigma D(t)/4$. Hence
$$
 B(t)\ge A_*D(t)^{4/3},\qquad
 A_*=\frac{3Cc_0}{v}\left(\frac{3}{K_+v^2}\right)^{1/3}.
$$
The exponent cancels the energy dependence of the ideal thermal count. With $c=aT_{\rm gas}/m$ the [thermal integrals](../HDBLAST_KINETICS_20261215/count.md) give $0.54B^{1/4}<c<0.541B^{1/4}$ and $\mathcal N_*>3.883c^3$. Thus $\mathcal N_*/D>3.883(0.54)^3 A_*^{3/4}$.

## 3. Energy spectrum

Let $d_E$ be total variation between the processed and target energy measures divided by $B$. Their common energy is at most $3cD$ plus the target integral of $(k-3c)_+$ against particle number. For $x=k/c\ge3$ the sum of occupation factors is at most $118e^{-x}$. Indeed, for $z=e^{-x}$ the difference $28/(1-z)+90/(1+z)-118=z(118z-62)/(1-z^2)$ is negative. Integrate $(x-3)x^2 e^{-x}$ from 3 to infinity to get $27e^{-3}$. Consequently
$$
 d_E \ge 1-\frac{3(0.541)}{A_*^{3/4}}
 -\frac{15\cdot118\cdot27}{106.75\pi^4e^3} .
$$
This diagnostic first combines species. It measures a minimum spectral mismatch, without assigning a relaxation time. The [arithmetic check](count.py) uses rational comparisons, fourth powers, $3.14159<\pi<3.14160$, positive exponential sums and the first 500 terms of $\zeta(3)$.
