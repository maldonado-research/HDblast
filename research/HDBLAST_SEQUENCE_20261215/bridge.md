# What if the resonance inherits occupied states?

[Study guide](README.md) · [Dilution inequality](retention.md) · [Empty-band comparison](late.md) · [Limits](bridge.csv) · [Occupied examples](occupied.csv) · [Code](bridge.py)

**An initially empty band is unnecessary for eventual depletion in the averaged sweep model.** A finite population can return energy to the field. Even with adverse phases, its finite comoving energy limits this effect. The result is asymptotic. It gives neither a reheating date nor a microscopic process that turns a nonthermal gas into visible matter.

The argument connects two descriptions by inequalities. It does not track individual mode phases from the first burst to the last.

## 1. Transfer conditions between regimes

Start with one of the 40 strong histories at zero 65 under the [early moment assumptions](proof.md). After this point allow any continuation obeying the quadratic [kinetic trace law](retention.md), including signed occupation changes at zeros. The Gaussian spectrum need no longer apply. Take $g=5.1\times10^{-7}$ and 160 equal couplings as in the weak example. Assume regular continued expansion. Switch description at $y_i=H_i/m=q_i g$ for $q_i=20,50,100$. This choice is a modeling assumption.

The [early bounds](proof.csv) give $y_{65}\ge\sqrt{w(1+B_\nu/d_+)}/a_+^2>0.00199>100g$. The upper virial estimate of the early proof needs no small gas fraction. With $x=a/a_{65}$, it gives $x^3r\le r_{65}/(1-3y_{65}/2)$. Positive hidden radiation ensures continued expansion reaches arbitrarily large $x$ for a global solution. Consequently $y$ falls to zero and reaches each proposed switch. The [monotone quantity](retention.md) bounds the hypothetical excess at the switch by

$$
 \Delta_i\le d_+(1+y_i+y_i^2)<0.067454 .
$$

Reset the scale factor to one at the switch. Let $W$ be the hidden density there. For one possible matching rule assign the momentum part of each live particle to free radiation, putting the remainder of its energy into the pressureless component,

$$
 R_i=\rho_{v,i}+\sum_j n_j p_j,\qquad
 E_i=S_i^2+U_i^2+\rho_{\psi,i}-\sum_j n_j p_j,\qquad
 E_i+R_i+W=y_i^2 .
$$

The sum denotes the physical momentum-energy density in the units of [the late calculation](late.md). This preserves density and occupation at the switch. The pressure and rest-mass assignment are approximations. Other matching rules work for the bound if they conserve energy, satisfy the initial occupation budget below and keep $E_i,R_i$ nonnegative. No early gas is counted twice.

## 2. A signed source with a finite incoming budget

Use $n=\ln a$ and primes in this note for derivatives in $n$. As in [the empty-band comparison](late.md), a new shell crosses physical momentum $m/2$ once. Write $f(n)$ for its mean **incoming** occupation, set by the initial particles with physical momentum $e^n m/2$ at matching. Assume equal particle and antiparticle occupations in each two-state description. The following inequalities also hold after averaging the per-state estimates. There is no subsequent inflow, scattering or replenishment before a shell crosses. Thus

$$
 0\le f\le1,\qquad b\int_0^\infty e^{4n}f(n)\,dn\le R_i,
 \qquad b=\frac{N}{24\pi^2}\left(\frac mM\right)^2.
$$

Modes already below $m/2$ and any prior light are part of $R_i$ but never contribute to the integral. The empty-band bound $R\le b/4$ for the entire radiation component is inapplicable here.

In the local rotating-wave model set $s=1-\exp(-\tau)$ with $\tau=g E/(b y)$. Positivity of the two-state density matrix gives the net change per mode

$$
 P=s(1-2f)+2\xi\sqrt{s(1-s)f(1-f)},\qquad |\xi|\le1.
$$

Here $\xi$ includes coherence and phase. The lower and upper estimates below apply per mode, then to the average. We have $-f\le P\le1-f$. In particular $P$ can be negative. The inequality $2\sqrt{s(1-s)f(1-f)}\le s/2+2(1-s)f(1-f)$ gives

$$
 \boxed{P\ge s/2-2f.}
$$

The dimensionless scalar and radiation densities now satisfy

$$
 E'=-3E-bP,\quad R'=-4R+bP,\quad y^2=E+R+We^{-4n}.
$$

The integrated occupation budget and $P\ge-f$ imply $R\ge0$. We consider global nonnegative solutions. We do not assume uniqueness of the phase prescription at a vanishing field amplitude.

## 3. Why the comoving field energy disappears

Let $D=e^{4n}E$ and $T=e^{4n}y^2$. Then $T'=D$ and $-2\le y'/y=-2+E/(2y^2)\le-3/2$. Thus $y\to0$ and $\tau\le gy/b\to0$. Eventually $s\ge\tau/2$ and $g/(4y)\ge2$. The signed source bound then gives

$$
 D'\le[1-g/(4y)]D+2b e^{4n} f(n)\le-D+2b e^{4n}f(n).
$$

The last term has finite integral. Starting at any sufficiently late $n_0$, the solution is bounded above by $e^{-(n-n_0)}D(n_0)$ plus the convolution of this integrable source with the decaying exponential. The convolution tends to zero by splitting the integral at a fixed late point and bounding the remaining tail by its integral. Its own integral is finite. Therefore

$$
 \boxed{D\to0,\quad \int_0^\infty D\,dn<\infty,\quad
 Y=\lim_{n\to\infty} e^{4n}R=T_\infty-W<\infty.}
$$

Particles need not be created at every passage. This conclusion relies on extrapolating the averaged law to late times. A continuing supply of high-momentum particles, coherent stress beyond the assumed equations or a failure of the local sweep approximation requires a different proof.

## 4. How much radiation must remain?

Since $P\le1$, the [integrated shell bound](late.md) still applies, now with initial $R_i$,

$$
 Y\ge R_i+\frac b4\left[\left(1+\frac{3E_i}b\right)^{4/3}-1\right].
$$

Normalize densities by $y_i^2$. Let $h=W/y_i^2$, $c=b/y_i^2$, $e=E_i/y_i^2$. Then $h\le d_i/(B_\nu+d_i)$ with $d_i=d_+(1+y_i+y_i^2)$. For given $h$, the lower limit $1-h-e+(c/4)[(1+3e/c)^{4/3}-1]$ increases in $e$ because its derivative is $(1+3e/c)^{1/3}-1$. A known minimum fraction $l$ of nonhidden energy in the field implies $e\ge l(1-h)$. The worst case uses the largest permitted $h$ and smallest permitted $e$. The resulting bounds across all switch choices and 40 initial histories are rounded up below.

| Minimum field share at matching | Ceiling on $B_\nu W/Y$ | Sufficient fraction of $Y$ reaching visible matter for 0.10 |
|---:|---:|---:|
| No minimum | 0.067454 | 98.90% |
| 10% | 0.051066 | 98.35% |
| 50% | 0.016535 | 97.18% |
| 90% | 0.008503 | 96.91% |
| 100% | 0.007484 | 96.88% |

The last column assumes the remaining fraction stays relativistic and decoupled. It follows from $(B_\nu+B_\nu W/Y)/(B_\nu+0.10)$ using the bound for each case. The first row follows already from preservation of the radiation budget and $T'\ge0$. The stronger rows exploit the limited supply of fermion states. None of the listed fractions is a demonstrated conversion efficiency.

## 5. Deliberately occupied examples

The [600 limits](bridge.csv) cover 40 histories, three switches and five lower limits on the field fraction. For each switch and $l=0.5,0.9$, choose the case with the highest bound, set the hidden fraction to its upper limit and the field fraction to $l$ of the remainder. These are synthetic boundary states. We put all initial nonhidden radiation in modes above the resonance, occupied at 0.9 up to $a_{\rm edge}=(1+4R_i/(0.9 b))^{1/4}$ in units of the initial resonant momentum. Later incoming modes are empty. Test $\xi=-1,0,1$, for [18 histories](occupied.csv).

For example, at $q_i=20,l=0.5$, the initial comoving radiation is about 0.4885 in units of $y_i^2$. At the band edge it drops to 0.00695–0.23210 as fermions give energy back. Subsequently it grows to about 6.59–6.98. The projected excess is 0.00944–0.01001, below the 0.016535 ceiling. These tests illustrate the sign reversal. The analytical result holds for any phases satisfying the assumptions.

[bridge.py](bridge.py) evolves $\ln(a^3E/y_i^2)$, $T/y_i^2$ and $a^4R/y_i^2$, splitting at the band edge. It checks density closure and compares DOP853 with RK45. The largest relative difference in recorded quantities was below $10^{-10}$. At $a^2=400q_i$ the source is the empty sweep and $H/\Gamma_0<0.04$. The logarithmic transfer rate $\alpha=(s/\tau)g/y$ is then increasing, as in [the late control](late.md). Since $D'=(1-\alpha)D$ there, $D/(\alpha-1)$ bounds the subsequent increase of $T$. The code checks this is below $10^{-8}y_i^2$. Run `python3 -I -B bridge.py` to verify the two tables.
