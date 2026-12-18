# How much tuning does the storage contrast require?

[Study](README.md) · [Calculation](variation.py) · [Results](variation.csv) · [Internal preparation control](spread.md)

The large change in binding depends strongly on how the coupling is specified. The main comparison holds $q=g^2/a=d=0.125$ exactly. Here we draw $q$ uniformly from $[d(1-r),d(1+r)]$ once for each trial and keep it fixed during the collision. The two donors have the same coupling $g=\sqrt{aq}$ to their neighboring lattice sites. The passing particle still couples with strength 2 to the odd combination. In each trial the target starts in its vacuum and the incident energy density is uniform on $[2.24,2.26]$. These distributions are sensitivity tests.

| Relative half-range of $q$ | Bound, matched | Bound, ±1% energies | Free, matched | Free, ±1% energies |
|---:|---:|---:|---:|---:|
| Fixed at center | 31.5110% | 0.0103% | 16.1948% | 47.6955% |
| 0.01% | 15.7702% | 0.4872% | 31.9356% | 47.2186% |
| 0.1% | 15.8003% | 14.2315% | 31.9055% | 33.4743% |
| 1% | 15.8818% | 15.7198% | 31.8240% | 31.9860% |

All entries are probabilities per incident particle. The sum of the two excited outcomes rounds to 47.7058% throughout. The third and fourth rows show why a high-contrast prediction at a single coupling would be unreliable. The [bare donor experiment](spread.md) uses different preparation and readout, so its values cannot be substituted in this table.

## The threshold explains the effect

Let $B=2d(W_0-1)>0$ and $b=2W_0-1$. The determinant of the eliminated two-donor matrix vanishes at the lower band edge for

$$
 q_{1,2}(h)=\frac{(b+1)d\mp\sqrt{(b-1)^2d^2+4bh^2}}{2b}.
$$

The deeper level exists across these intervals, but is invisible to the odd source at matching. The shallower level occurs below the band precisely above $q_2$. At $h=0$ there is also a normalizable odd state exactly at $q_2=d$. At $h>0$ the edge vector has a nonzero even component and fails the norm test. See [the pole count](threshold.md).

At $h=0.00125$, $(q_2-d)/d$ is about 0.00968%. Only 1.596% of draws have the shallow level when $r=0.0001$. It contributes about 97.88% of the **bound channel** in that ensemble. At $r=0.01$ almost half the draws have the level, close to the matched fraction.

### A limiting law for a shrinking uncertainty

Let $P_*$ be the exactly matched, tuned bound probability, about 0.31511. For $h\downarrow0$ set $q=d+u h^2/B$ with $u$ uniform on $[-R,R]$, $R>0$ fixed. Use the same distribution when testing the matched control, with only its donor splitting reset to zero. Then the bound probabilities converge as follows.

$$
 \mathbb E P_{\rm bound}^{\rm matched}\longrightarrow P_*/2,\qquad
 \mathbb E P_{\rm bound}^{\rm split}\longrightarrow
 P_*\,\frac{(R-1)_+}{2R}.
$$

For the matched control every $u>0$ produces a shallow level whose odd spectral weight tends to $1/A$, $A=1+dW_0/a$. To see this, at binding energy $a x^2$ its normalization is $[1+q(2w+xw')/(2a)]^{-1}$ with $w(x)=W(-ax^2)$. The threshold expansion gives $w(0)=W_0$ and a bounded right derivative. For $u<0$ no odd level is present. Thus even a symmetric spread of vanishing width gives half the point value if the bound channel is resolved before the width goes to zero.

For the split system, $q_2=d+h^2/B+O(h^4)$. At fixed $u>1$ the shallow odd weight tends to $1/A$ by the simple pole argument in [the crossover calculation](crossover.md). At $u<1$ the shallow level is absent. The deeper level's odd weight tends to zero. The flux factor multiplying the atom in [the contact proof](scattering.md) converges uniformly over incident energies by norm continuity of the internal Hamiltonian and the common positive kinetic margin. Bounded convergence over $u$ proves both results, since $u=0,1$ have zero probability. For a fixed continuous spread of nonzero width the difference instead tends to zero as $h\to0$ by continuity away from the single crossing. These are infinite-time channel statements. A finite observing time can give a different result.

## Reproduction and independent controls

For each available pole at $e_j=-a x^2$ with total donor probability $Z_j$ and odd fraction $o_j$ of its donor vector, multiply $Z_jo_j$ by the incident-energy average of $2t(E)^2/(\sqrt E\sqrt{E-1-e_j})$. Sum over poles to obtain bound probability. Multiply each contribution by $1+e_j$ for bound energy or by $Z_j$ for the long-time mean donor probability. Distinct levels can beat, so the latter is a time average. Free probability is total excitation minus bound probability.

The [spread code](spread.py) supplies two parameterizations for locating and normalizing the poles. The first integration uses $x$ and the Jacobian of $q(x)$, with a Laplace representation for the cubic Green function and geometric refinement near the crossing. The direct comparison integrates over $q$, solving for $x$ with an angular elliptic-integral representation. At matching the deep level is dark. For the shallow branch use $q-d=(a+dw)x^2/(1-x^2w)$ in the first method and a square substitution in the excess coupling in the second. The two calculations share the following recoil weight.

For $z=E-1+t^2$, express $L$ as

$$
 L=\frac{2}{\pi}\int_0^\infty\langle D_-,(z-H_h)^{-1}D_-\rangle\,dt .
$$

This follows by scalar spectral integration. The diagonal donor entries of $z-H_h$ after elimination are $z-d-aq R_\pm$, where

$$
 R_\pm=\frac1{z-a}\sum_{n=0}^\infty v^{2n}(P_n\mp v P_{n+1}),\qquad
 v=\frac{a}{z-a}.
$$

The $P_n$ are [cubic return probabilities](watson.md). Expand the free lattice resolvent at the two contacts, using contact weights $e/a$ for odd parity and $2-e/a$ for even parity. The absolute value of $v$ is at most $0.48/0.76$. We sum 50 terms, invert the two-by-two matrix and map $t=s/(1-s)$ for Gauss–Legendre integration. In the code the array named plus uses the minus sign inside the return series because the resolvent is evaluated above the band.

The saved calculation uses 24 nodes per panel, with 144 nodes in the subtracted Bessel integral. Varying the main order from 12 to 32 changed tabulated quantities by less than $7\times10^{-11}$ in the reference run. The direct coupling check agreed within $3\times10^{-14}$ on bound probabilities, shallow contributions, bound energies and mean donor probabilities. These are empirical comparisons. Only the [fixed-coupling study](bounds.md) gives directed enclosures of the recoil probabilities.
