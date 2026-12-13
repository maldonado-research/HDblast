# Can magnetic fields turn off enough pair production to stop the scalar?

In a strong magnetic field the electric field measured by the shell can overstate the electric strength available for tunneling. For example, perpendicular fields with $|B|\ge |E|>0$ give zero pair production in the constant-field approximation. A positive lower fraction of the electric-only rate cannot cover this case.

**The no-turn conclusion survives this change of rate in the projected model.** The proof allows both curl signs through magnitude 4096, gradients through degree 4096 and motion of the particles. In that band the combined density of particles and waves stays below $9.1\times10^{-14}$ in shell units through proper model time $t=.002$. From $s=300000$ to that deadline the scalar speed exceeds .118, and the density is below $1.31\times10^{-11}$ of scalar kinetic density. The result uses a prescribed local production law. It is a bound on a class of finite spectra, with no simulation of thousands of harmonics.

The main change is to count only the electric impulse still available after a magnetic allowance. For late large impulses we need only the most recent part of the trajectory. This limits the distance particles can travel before their energy is counted. Additional tests allow production to fail in selected regions even when the field invariants would permit it.

## Assumptions and units

Use the [shell equations and fields](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md), [shell enclosures and work bound](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/excursion.md) and [moving-particle estimates](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/motion.md). Both prescribed incident signals at both archived resolutions are covered. The shell is contracting, with $\alpha$ its radius divided by its contact radius. Use conformal time $d\eta=ds/\alpha$ and write primes for its derivatives. Use normalized volume on the unit three-sphere, with averages $\langle\cdot\rangle$ and spatial root mean square $\|\cdot\|_2$.

The matrix $P$ has fixed orthonormal columns ($\langle P^\top P\rangle=\mathrm{Id}$) from either sign of curl with $2\le |n|\le N$ and gradients of degrees $1$ through $N$. Use a purely magnetic seed with $|x(0)|^2\le10^{-35}$, zero magnetic coefficients for gradients and no initial particles. Set $A'=y$, $A(0)=0$, $F=PA$, $X=P x(0)$ and $\sigma=1/(a_0\lambda)\le S=1/(4.699\cdot452540941)$. The comoving fields are
$$
 E=\partial_\eta F,\qquad B=-X-\sigma\operatorname{curl}F.
$$
Here $B$ denotes the magnetic field. Require causal collisionless motion under the Lorentz force, retention of all particles, and consistent global work including the energy of newly created particles. In particular use their actual positions in projecting the current. The source is specified below.

## 1. The electric strength in the local source

Define the nonnegative proper field strengths by
$$
 \mathcal E^2-\mathcal B^2=|E|^2-|B|^2,\qquad
 \mathcal E\mathcal B=|E\cdot B|.
$$
These invariants give the magnitudes in a frame with collinear fields when one exists. For null fields set both strengths to zero by continuity. See [von Eckardstein et al., section 3.1](https://arxiv.org/abs/2408.16538) for the boost and [Kim and Page, equations (3) and (36)](https://arxiv.org/abs/hep-th/0301132) for the constant-field mean spinor pair number per four-volume. In the shell normalization the local approximation for **both charges** is
$$
 C'_{\rm inv}=\kappa\mathcal E^2\,b\coth b\,
 e^{-\pi\mu^2\alpha^2/\mathcal E},\qquad
 b=\pi\mathcal B/\mathcal E,\qquad \kappa=\frac{.303^2}{2\pi^3}.
$$
Set $b\coth b=1$ at $b=0$ and the whole rate to zero at $\mathcal E=0$. The mean pair rate counts production events per invariant four-volume. Counting both members and converting to comoving quantities uses the same factors as the previous electric-only source. No extra boost factor multiplies the number of events. The vacuum persistence exponent involves a different series.

A boost can increase the energy of both particles at birth. For equal weights of opposite charges a useful baseline is zero mean of charge-signed initial momentum conditional on birth time and location. This holds if the two signs have identical conditional mean four-momenta in the production frame and are boosted together. The common drift then cancels in their **signed** mean, while the full birth energy must be paid. To cover imperfect cancellation, every estimate below actually permits the norm of this conditional signed mean in the shell frame to be as high as $P_0=10$ in comoving momentum units. This is a trial allowance. No particular microscopic momentum distribution or polarization current is established here.

The baseline takes $C'=C'_{\rm inv}$. It suffices that the actual nonnegative source satisfy $C'+\delta\ge\xi C'_{\rm inv}$ on the advances used below, where $\delta=10^{-23}$ and $\xi=1$ by default. The useful inequalities are
$$
 b\coth b\ge1,\qquad \mathcal E\ge (|E|-|B|)_+ .
$$
The latter follows from $\mathcal E^2\ge |E|^2-|B|^2$ when $|E|>|B|$. This deliberately discards some usable electric field.

## 2. Count only the recent part of a large excursion

Put $T_*=906000$, $X_0=3.17\times10^{-18}$ and consider a hypothetical first hit $|A(T)|=R$ of the increasing boundary
$$
 R(\eta)=\rho T_* e^{a(\eta/T_*-1)},\qquad R=R(T),\qquad \tau=T/T_*\le1 .
$$
Here $a>0$ sets the growth of a trial function. For $\tau\le c$ use the whole history from contact. Otherwise use only the last $hT_*$ with $0<h\le c$. Call its start $t_0$ in conformal units, and write $u=(T-t_0)/T_*$ for the dimensionless window duration, distinct from scalar speed in the shell equations. The length at a birth site $z$ is $L(z)=|F(T,z)-F(t_0,z)|$. Orthonormality and the triangle inequality give
$$
 \ell R\le\|L\|_2\le2R,\qquad
 \ell=\begin{cases}1&\text{from contact},\\1-e^{-ah}&\text{late window}.\end{cases}
$$
Only the impulse record is measured relative to the start of the window. The physical fields, particles, magnetic seed and work budget continue from contact.

For a particle born at $z$ during the window, compare its signed momentum increment with $F(T,z)-F(\eta_{\rm birth},z)$ in a parallel frame based at birth. As in the [transport proof](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/motion.md), for actual velocity $v$ the force is $D_\eta F-\sigma(\nabla F)^\top v-v\times X$. Let $S_r$ take the supremum of the magnitude in the ball of radius $r$ about $z$. Bound the difference for **all** such births by
$$
 H(z)=\int_{t_0}^T \Big[
 \sigma S_r(\|\nabla F(T)\|_{\rm op})
 +\sigma S_r(\|\nabla F(\eta)\|_{\rm op})+S_r X\Big] (z)\,d\eta,
 \qquad r=\sigma(\eta-t_0).
$$
The first term compares the frozen terminal field along the actual path. The other two control accumulated force. A particle born in this window cannot travel farther than $r$ by time $\eta$.

Let $w=S T_*(N+1)$, $m(u)=(e^{wu}-1)/w$, $j(u)=(e^{wu}-e^{-au})/(w+a)$. The accessible-ball estimate gives
$$
 \frac{\|H\|_2}{R}\le T_*\left[
 S(N+2)(m(u)+j(u))+\frac{X_0}{R}m(u)\right].
$$
Indeed the frozen field costs $m(u)$ and the historical field costs $\int_0^u e^{wz-a(u-z)}dz=j(u)$ since $|A(\eta)|\le R e^{-a(T-\eta)/T_*}$. Both integrals increase with the speed bound and duration. Independently, the source may be suppressed by magnetic fields. This second loss is controlled at the birth sites by
$$
 \frac1R\left\|\int_{t_0}^T |B(\eta,\cdot)|d\eta\right\|_2
 \le T_*\left[\frac{X_0u}{R}+SN\frac{1-e^{-au}}a\right].
$$
Here $\|\operatorname{curl} F\|_2\le N|A|$ by orthonormality. The transport and source losses have different roles.

## 3. A lower cost that allows magnetic dominance

At each site project $F(\eta,z)-F(t_0,z)$ onto the direction of its terminal difference. Let $M$ be the running maximum of this scalar projection, capped at $L_{\rm eff}=(L-H-P_0)_+$. Use zero if $L=0$. On its advancing records the projection equals $M$, with $0<M'\le |E|$ almost everywhere there. Define
$$
 v_0=(M'-|B|)_+,\qquad d_0=\int_{t_0}^T v_0\,d\eta .
$$
Then $v_0\le\mathcal E$. Since $M(T)=L_{\rm eff}$, subtracting the integrated magnetic allowance suffices to bound the lost advances. In root mean square,
$$
 \|d_0\|_2\ge \ell R-\|H\|_2-P_0-\left\|\int_{t_0}^T|B|\,d\eta\right\|_2.
$$

To allow nonuniform suppression, put $\lambda_s=1$ where $\mathcal E=0$. Elsewhere set
$$
 \lambda_s=\min\left(1,\sqrt{\frac{C'+\delta}
 {\xi\kappa\mathcal E^2\exp(-\pi\mu^2\alpha^2/\mathcal E)}}\right).
$$
Everywhere use $v_s=\lambda_s v_0$, $U(\eta)=\int_{t_0}^\eta v_s\,d\eta'$ and $d=U(T)$.

The full invariant law gives $\lambda_s=1$. For a chosen loss tolerance $p$ assume on the corresponding candidate windows
$$
 \langle d_0(d_0-d)\rangle\le p\langle d_0^2\rangle .
$$
This weights missing advances by the site's available impulse length. A 50% tolerance refers to this weighted quantity. It makes no assertion about the fraction of particles, elapsed time or energy. Cauchy–Schwarz gives $(1-p)\|d_0\|_2\le\|d\|_2\le2R$. This condition can admit intervals with zero births. A separate parameter $\xi$ reduces the reference rate uniformly.

Since $v_s\le\lambda_s\mathcal E$ and $\pi\mu^2\alpha^2<.258$, one has $C'+\delta\ge\xi\kappa v_s^2e^{-.258/v_s}$ wherever $v_s>0$. A counted cohort's mean terminal energy is at least $L-M-H-P_0=L_{\rm eff}-M\ge d-U$. This uses the conditional signed mean at birth, the common error bound and $v_s\le M'$. Older particles contribute nonnegative energy. Sum over birth sites, so no change to terminal spatial coordinates is needed. For a mean terminal comoving energy $\overline\omega_T$ per charge born at a given site and time, this gives
$$
 \int_{t_0}^T C'\overline\omega_T\,d\eta
 \ge \xi\kappa\int_0^d (d-U)v_s e^{-.258/v_s}\,dU
 -\delta uT_* d .
$$
Indeed we can first use $C'(d-U)$ on the advancing records and subtract at most $\delta d$ per unit time there. This subtraction remains valid even at a record with no births. Denote the total comoving particle energy at $T$ by $D$ and the summed wave and particle energy by $Q$.

Use the measure $dU/d$ at each site with $d>0$. Under it $U$ is uniform on $[0,d]$ and the mean of $1/v_s$ is at most $uT_*/d$. The geometric mean of $(d-U)v_s e^{-.258/v_s}$ is therefore at least $d^2 e^{-.258 uT_*/d}/(\mathrm e\,uT_*)$. This bounds the arithmetic mean below. Multiply by $d$ and average over sites, using convexity of $x^{3/2}e^{-k/\sqrt x}$ for $x\ge0$, with value zero at zero. If $\|d\|_2\ge fR$, the particle cost and [available work](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/excursion.md) at the hit obey
$$
 \frac{D}{R^2}\ge
 \frac{\xi\cdot.00147 f^3 R}{2.72\,uT_*}e^{-.258 uT_*/(fR)}
 -\frac{2\delta uT_*}{R},\qquad
 \frac{Q}{R^2}\le\frac{5.01\times10^{-36}}{R^2}
 +1.98\left(\frac{2X_0}{R}+\frac{5.65\times10^{-9}N}{12}\right).
$$
The omission term uses $\langle d\rangle\le2R$. The work bound counts both signs of curl from contact, even when the particle lower bound uses a short window.

## 4. Checked examples

The [checker](proper.py) covers $[0,c]$ in 100 closed subintervals. It uses the radius at the left endpoint as a lower bound and the duration at the right endpoint as an upper bound. For all later hits use the single window length $h$ and radius bounded below by $R(cT_*)$. Every interval gives a lower cost more than 1.10 times the upper budget. This contradicts $D\le Q$. The undivided work bound with $R=\rho T_*$ therefore holds throughout and closes the same shell bootstrap. At $N=4096$ with the baseline rate, $f>.119$ and the cost ratio exceeds 1.30.

| Cutoff | Rate multiplier $\xi$ | Allowed loss $p$ | $a$ | $\rho$ | $c$ | $h$ | Density ceiling |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 1 | 0 | 1 | .037 | 1 | — | 2.6 × 10⁻²⁴ |
| 512 | 1 | 0 | 2 | .15 | 1 | — | 1.8 × 10⁻²¹ |
| 1450 | 1 | 0 | 3.9 | 1.4 | .46 | .16 | 4.4 × 10⁻¹⁹ |
| 2048 | 1 | 0 | 5 | 5.2 | .355 | .122 | 8.5 × 10⁻¹⁸ |
| 3000 | 1 | 0 | 6.5 | 40 | .265 | .087 | 7.4 × 10⁻¹⁶ |
| 4096 | 1 | 0 | 8.4 | 380 | .202 | .064 | 9.1 × 10⁻¹⁴ |
| 12 | 3 × 10⁻⁹ | 0 | 1 | 10000 | 1 | — | 1.84 × 10⁻¹³ |
| 512 | 10⁻⁵ | 0 | 2.7 | 600 | 1 | — | 2.9 × 10⁻¹⁴ |
| 1450 | .001 | 0 | 4.8 | 250 | .455 | .214 | 1.4 × 10⁻¹⁴ |
| 1450 | 1 | .1 | 3.9 | 1.7 | .46 | .16 | 6.5 × 10⁻¹⁹ |
| 1450 | 1 | .5 | 3.9 | 6 | .46 | .16 | 8 × 10⁻¹⁸ |
| 1450 | 1 | .9 | 3.9 | 450 | .46 | .16 | 4.5 × 10⁻¹⁴ |
| 3000 | 1 | .5 | 6.5 | 230 | .265 | .087 | 2.5 × 10⁻¹⁴ |
| 4096 | 1 | .1 | 8.4 | 460 | .202 | .064 | 1.33 × 10⁻¹³ |

Run the [parent bounds group](https://github.com/maldonado-research/HDblast/tree/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213) for the shell enclosure, then run the following command in this study.

    python -I -B proper.py

All comparisons in this checker use rational arithmetic. A Taylor sum with a geometric remainder bounds the increasing exponential from above, a positive partial sum bounds it from below, and repeated squaring with downward rounding bounds the decreasing exponential from below. Printed decimals are for inspection.

The weighted loss assumption still requires a physical test. A coherent quantum current need not admit a nonnegative local source or a retained-particle description. The argument does not establish that these conditions hold for the actual fields, that the spectrum has a finite physical cutoff, or that the resulting particle population can produce a hot universe.
