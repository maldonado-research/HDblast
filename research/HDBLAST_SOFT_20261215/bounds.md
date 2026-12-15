# How much energy can very soft modes carry?

[Study guide](README.md) · [Calculation](bounds.py) · [Four bounds](bounds.csv) · [Earlier finite-duration kernel](../HDBLAST_PLASMA_20261215/duration.md)

**Even including each scalar's lepton partner, all momenta below the old on-shell scalar edge contribute less than $7.38\times10^{-18}$ of the initial nonhidden energy in comoving units in these four tests.** In the three faster examples any scalar reaching unit occupation must have a reduced physical wavelength longer than the Hubble length. For the slowest example the bound leaves that comparison open.

These are uniform bounds in a specified first-order transition model. They require neither a particular time profile nor a lower momentum cutoff. The calculation concerns bare pair weights and free energies. It cannot identify real heat, the production of a condensate or the effect of many subsequent collisions.

## 1. The maximum momentum at unit occupation

Set $v=\ln a$ with $a=1$ at the empty start, $q=H/(gm)$, $q_i=20$, $g=5.1\times10^{-7}$, $\mu=0.01$, $\kappa=\sqrt{1-4\mu^2}$ and $p_*=\kappa/2$. Here $H$ denotes the Hubble rate, while $f_H$ is the per-state scalar occupation. Use comoving scalar momentum $k=a|\mathbf p_{\rm phys}|/m$, parent momentum $P=p_*e^z$ for birth at $z$, and edge $c_-=(1-\kappa)/4$. The four deadlines $T$ are the [earlier horizons](../HDBLAST_PLASMA_20261215/duration.csv) for the given parent rest width to mass ratio $\eta$.

Use the [finite-time transition probability](../HDBLAST_PLASMA_20261215/duration.md) for independent unpolarized parents and massless daughters. The adiabatic parent spinor couples to a chiral lepton and a conformally coupled scalar. Populations at each birth are at most unity per state. The vertex envelope may depend on birth and time but is independent of direction and has magnitude at most one. Stimulation, inverse reactions and later collisions are absent. For $0\le v\le T$ allow every expansion history satisfying

$$
 Qe^{-3v/2}\le q(v)\le q_i e^{-3v/2},\qquad
 Q^2=q_i^2-W-\kappa^3(e^{3T}-1)/(3\beta)+We^{-T}.
$$

Here $W$ is the hidden comoving energy and $\beta$ is the calibration parameter in the [earlier conventions](../HDBLAST_PLASMA_20261215/bound.md). Truncating the envelope at any observation time leaves the same bounds valid.

The angular triangle inequality in section 2 of the earlier calculation gives, for $0<k\le c_-<P$,

$$
 f_H(k)\le A(1/k+b k),\qquad b=\frac{2}{3\mu^2},\qquad
 A=F\int_0^T e^z\left(\int_z^T e^{3v/2}dv\right)^2dz,\qquad
 F=\frac{80\eta\mu^2\kappa^2}{\pi(gQ)^2}.
$$

The angular average supplies $1+b k^2$ and the remaining $1/k$ comes from the per-mode normalization. Since $bc_-^2<1$, this upper bound decreases throughout the soft band. With $4bA^2<1$ the smaller root of $A(1/k+b k)=1$ is $2A/(1+\sqrt{1-4bA^2})$. The root alone improves the band limit in three cases.

For the slow case the root lies above $c_-$. To cover that case too, extend the angular argument in section 3 of the [finite-duration proof](../HDBLAST_PLASMA_20261215/duration.md) down to $k_s=0.983c_-$. For $k_s\le k\le c_-$ let $L$ be the conformal interval from birth to $T$ in units of $1/m$. Write $u=e^{T/2}$ and $D(r)=1-r^2/36+r^4/675$. Then

$$
 r_z=\frac{2k_s(u-e^{z/2})}{gq_i}\le kL\le \frac{2c_-(u-1)}{gQ}<2 .
$$

The squared angular integral for the dominant helicity uses a sinc kernel whose norm is at most $L D(kL)$. The polynomial decreases over this interval, so replace $D(kL)$ by $D(r_z)$. For the two helicity weights use the upper edge $c_-$ and for the $1/k$ prefactor use $k_s$. The resulting uniform cap in this strip is

$$
 \frac{F}{k_s}\int_0^T e^z\,2(u-e^{z/2})
 \left[(1+c_-/p_*)D(r_z)+2(c_-/\mu)^2\right]
 \left(\int_z^T e^{5v/2}dv\right)dz .
$$

It is below 0.999627 even in the slowest case. The previous study already excludes unit occupation for $k\ge c_-$. Thus, **at any time through $T$**,

$$
 f_H(k)\ge1\quad\Longrightarrow\quad
 0<k\le K=\min\left(k_s,\frac{2A}{1+\sqrt{1-4bA^2}}\right).
$$

This is a necessary condition. It makes no assertion that a first attainment exists. For example, if $k f_H$ has a positive limit at a time, there are already arbitrarily soft modes with $f_H>1$ at that time.

## 2. A large occupation need not carry much energy

Define $\rho_0=3M_{\rm Pl}^2(gm)^2$, $C=\rho_0/m^4=160\beta/(8\pi^2)$ and $d=4/(2\pi^2 C)$ for four scalar states. For any $0<x\le c_-$, the bounds on scalar count $ma^3 n_H/\rho_0$ and energy $a^4\rho_H/\rho_0$ integrated below $x$ are

$$
 B(x)=d A(x^2/2+b x^4/4),\qquad
 V(x)=d A(x^3/3+b x^5/5).
$$

These follow by integrating $d k^2 f_H$ and $d k^3 f_H$ against $dk$. The powers $x^2,x^3$ quantify the largest possible infrared truncation error from omitting a band near zero. They allow a divergent per-state occupation while excluding any finite count or energy concentrated at zero from this continuous kernel. A separate delta function would be an extra hypothesis.

A soft scalar can come with a hard lepton. Momentum conservation gives the lepton momentum $y=|\mathbf P-\mathbf k|\le p_* e^T+k$ even when the finite-time transition lacks an energy delta function. Thus the total **pair** energy in units of the initial nonhidden comoving budget $J_i=q_i^2-W$ is bounded by

$$
 R(x)=\frac{p_* e^T B(x)+2V(x)}{J_i}.
$$

Use $x=c_-$ for the whole soft band or $x=K$ to bound the contribution of all modes at or above unit occupation, including their partners. This counts the full energy in those modes, including the part below unit filling. The denominator refers to the initial budget. Neither a closed energy balance during switching nor a total energy integrated to infinite momentum is assumed.

## 3. Comparing wavelengths with expansion

The comoving Hubble wavenumber is $aH/m=g e^v q(v)\ge h=gQ e^{-T/2}$. Therefore a scalar with $f_H\ge1$ satisfies

$$
 \frac{|\mathbf p_{\rm phys}|}{H}\le K/h,\qquad
 \int_0^v \frac{k e^{-s}}{g q(s)}\,ds
 \le \frac{2K(e^{T/2}-1)}{gQ}.
$$

The second inequality bounds the free phase even when measured all the way from the initial time. As another scale comparison, the homogeneous number density of scalars in these modes times $4\pi/(3H^3)$ is at most $\mathcal N=4\pi C B(K)/(3h^3)$.

| $\eta$ | $K/c_-$ | $K/h$ | Phase in radians | $R(c_-)$ | $R(K)$ | $\mathcal N$ |
|---:|---:|---:|---:|---:|---:|---:|
| $10^{-10}$ | 0.983 | 5.644 | 1.645 | $7.38\times10^{-18}$ | $7.13\times10^{-18}$ | 79.0 |
| $10^{-8}$ | 0.029944 | 0.149 | 0.003827 | $1.63\times10^{-19}$ | $1.46\times10^{-22}$ | 0.00140 |
| $10^{-6}$ | 0.002662 | 0.0131 | 0.0000331 | $1.42\times10^{-20}$ | $1.01\times10^{-25}$ | $9.47\times10^{-7}$ |
| $10^{-4}$ | 0.0002631 | 0.001290 | 0.000000326 | $1.40\times10^{-21}$ | $9.64\times10^{-29}$ | $9.12\times10^{-10}$ |

The table rounds upper bounds upward. A ratio below one means the reduced wavelength $1/|\mathbf p_{\rm phys}|$ exceeds $1/H$. A Hubble length supplies a comparison scale. The causal horizon depends on the expansion history. For a free conformally coupled massless scalar this comparison does not itself invalidate conformal modes. It does make the interpretation as a local gas of independently resolvable particles questionable. Multiplying a homogeneous mode density by a volume says nothing about local detection or the particle content of a particular finite region. No infrared cutoff follows from this argument.

## Reproduction

Run **python3 -I -B bounds.py** to verify [the four rows](bounds.csv), or add **--write** to rebuild them. The [script](bounds.py) uses the deadlines above and the [seed row](../HDBLAST_SEQUENCE_20261215/late.csv) for case 0-16384, stretch 1, drag 0.3, charge parameter 1/3, start 20, model sweep. It evaluates the two birth integrals in 48-decimal interval arithmetic and compares both to SciPy quadrature. It also integrates the rescaled count and energy moments independently. The numerical checks address the formulas under their stated assumptions.

The columns give $\eta,T,A$, the strip cap, $K$, both ratios, the phase cap, then $B,V,R$ at $c_-$, the same three bounds at $K$, $\mathcal N$ and the [derivative bound](spectrum.md) for $k f_H$. CSV entries use nearest rounding to 13 significant digits. The proof and inequalities use the unrounded values.
