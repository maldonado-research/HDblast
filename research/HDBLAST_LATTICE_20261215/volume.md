# Energy fluctuations in a large lattice

[Study](README.md)

At fixed duration the donor loss, daughter energy and total work per cell each have a thermodynamic limit in mean and variance bounded by a constant times $1/M$, where $M$ is the number of cells. The work distribution can have width even when its mean vanishes. The estimates below include the motion of the fermions throughout the pulse and allow independent local noise on the memories.

## The measured quantities

Take a periodic cubic lattice of even side $L\ge4$ in $d=1,2,3$, with $M=L^d$ and degree $D=2d$. At each site there are two families of fermionic donors $a$, bosons $b$, fermions $c,d$ and one two-state memory shared by both families at that site. Prepare each donor independently with probability $p>0$, all daughters empty and each memory independently in $I/2$. Use the same local interaction at every site. It converts $a\leftrightarrow b+c$ with the corresponding memory matrix and redirects $c_1c_2\leftrightarrow d_1d_2$. Each $n_{a,yf}+n_{b,yf}$ is conserved, where $y$ denotes a site and $f$ a family. Thus an ordinary boson can be restricted to occupations zero and one for this preparation.

With total number operators $N_i$ and an irrelevant constant memory energy suppressed, write

$$
H_{\rm rest}=2N_a+N_b+N_c+N_d,\qquad
H_0=H_{\rm rest}+JK,\qquad
K=\sum_{e=\{y,z\}}\sum_{f=1,2}
(c_{yf}^\dagger c_{zf}+c_{zf}^\dagger c_{yf})=\sum_e K_e .
$$

Count each nearest-neighbor bond once. Take real constant $J$ and a spatially uniform local pulse $g(u)V$ over duration $T$ with exposure $x=\int_0^Tg(u)\,du$. The estimates apply to a square pulse, with bare energies measured immediately before switch-on and after switch-off. They also apply to piecewise continuous real envelopes. Both $H_{\rm rest}$ and $N_b-N_c-N_d$ commute with the evolution. The latter is initially zero.

For two projective measurements of $H_0$, the first leaves the initial mixture unchanged. In every populated initial energy sector the measured value equals the rest energy because $K$ annihilates the empty $c$ modes. Rest energy remains sharp at this value in that conditional state. Since $[H_{\rm rest},K]=0$, **the entire distribution of final minus initial bare energy equals that of a final measurement of $JK$**. This uses the specified preparation and energy projections. It does not assign a work operator to arbitrary initial states.

The loss of donor rest energy similarly has the distribution of $2N_b$ by conservation of $N_a+N_b$. The final daughter energy is $2N_b+JK$. These final observables commute, and the initial donor energy can be resolved jointly with the initial bare energy without changing the preparation. Define

$$
O_y=(n_{b,y1}+n_{b,y2})/2,\qquad
k_y=\tfrac12\sum_{e\ni y}K_e.
$$

Each flavor hopping term has norm one on its two modes. Thus $\|K_e\|\le2$ and $\|k_y\|\le D$. Each row below gives the final observable per cell divided by four as $M^{-1}\sum_y A_y$. The bound $a$ is for $\|A_y-\alpha I\|$ with the indicated constant removed.

| Quantity | $A_y$ | $\alpha$ | $a$ |
|---|---|---:|---:|
| Donor loss | $O_y$ | $1/2$ | $1/2$ |
| Daughter energy | $O_y+Jk_y/4$ | $1/2$ | $1/2+\lvert J\rvert D/4$ |
| Total work | $Jk_y/4$ | $0$ | $\lvert J\rvert D/4$ |

To divide by the initial **mean** donor energy $4pM$, divide each spatial average by $p$. The normalization stays deterministic even for runs with no incoming donors.

## Optional memory rotations

Allow independent rate $r\ge0$ Poisson events on each memory during the pulse. At each event choose a unitary independently and uniformly from $I,i\sigma_x,i\sigma_y,i\sigma_z$. Averaging over this choice replaces that memory by $I/2$ tensored with the partial trace over it. These operations preserve all the rest-energy and number identities used above. With kicks present, the two-measurement work includes energy exchanged with the kicks as well as the switches. It does not resolve them separately.

Condition on the entire schedule of rotations before computing the evolution. All prescribed deterministic controls are held fixed. For independent Poisson noise the final expectations and variance below include both quantum measurement and trajectory randomness. Common random pulse durations or a random control shared across sites would require a separate term for variations in the conditional mean.

## Symmetric work fluctuations

The [antiunitary symmetry](certificate.md) holds for each realization of the memory rotations. It preserves the evolved mixture, sends $JK$ to $-JK$ and leaves $2N_b$ unchanged. Therefore it exchanges the joint spectral projectors for positive and negative work of the same magnitude at fixed donor loss. The projectors have real probabilities, so the **full work distribution is symmetric even conditional on any measured donor loss of nonzero probability**. This also proves that all odd conditional work moments vanish.

## A bound on propagation

All observables and interactions here are even in fermions. Disjoint such operators commute and their expectations factorize in the initial product state. Remove all single-site evolution, including any rotations, in an interaction picture. This rotates each observable within its support and leaves time-dependent edge Hamiltonians $h_e(u)$ of norm at most $2|J|$. Write $\tau_{v,u}$ for the resulting Heisenberg evolution from $v$ back to $u$. The argument works unchanged if some bonds are removed. For each fixed realization the bounds are uniform in the single-site evolution.

For an even operator $B$ supported on $Y$, let $C_B(X,v)$ be the supremum of $\|[\tau_{v,u}(A),B]\|$ over even unit-norm operators supported on $X$, at fixed $u$. Then

$$
C_B(X,v)\le 2\|B\|\,{\bf1}_{X\cap Y\ne\varnothing}
 +4|J|\sum_{e\cap X\ne\varnothing}\int_u^v C_B(e,w)\,dw .
$$

Indeed, differentiate the commutator using only the bonds touching $X$, since the others commute with $A$. By the Jacobi identity one term generates unitary conjugation of the commutator by the evolved sum of those bonds. Each remaining term has norm at most $2\|A\|\|[\tau_{w,u}(h_e(w)),B]\|$. Integrating gives the displayed inequality.

At order $n\ge1$ there are at most $|X|D(2D)^{n-1}$ sequences of successively touching bonds starting on $X$. A sequence reaching $Y$ needs at least $q=\operatorname{dist}(X,Y)$ bonds. The time integrals give $(v-u)^n/n!$, and the residual term tends to zero by $C_B\le2\|B\|$. With $z=|J|T$ and $v-u\le T$ this gives

$$
C_B(X,v)\le 2\|B\|\,|X|\sum_{n\ge q}\frac{(8Dz)^n}{n!}.
$$

Write $A_y(T)$ for the evolved centered observable from the table, including the single-site rotations. Let $A_{y,R}(T)$ use only cells at graph distance at most $R\ge1$ from $y$, with open boundaries. Initially the operator support lies in the radius-one star. Duhamel comparison with all crossing bonds removed integrates the commutators of those bonds with the cut evolution of the observable. There are at most $D(2R+1)^d$ crossing bonds and their distance from the star is at least $R-1$. Consequently

$$
\|A_y(T)-A_{y,R}(T)\|\le a\,b_R,\qquad
b_R=4zD(D+1)(2R+1)^d\sum_{n\ge R-1}\frac{(8Dz)^n}{n!}.
$$

At every fixed $z$ this tends to zero faster than any inverse power of $R$. For $L>2R+1$ the cut problem is independent of $L$. Thus local expectations converge as $L$ grows. The same approximation applied to a pair of local observables gives convergence of every fixed-separation correlation.

## Spatial averages

For sites at distance $q\ge3$ take $R=\lfloor(q-1)/2\rfloor$. The cut balls are disjoint. At fixed schedules their covariance vanishes in the initial product state. Each cut expectation depends only on the rotations in its own ball, so the product still factorizes after averaging over the independent schedules. Replacing the two operators in the product and in the product of their means costs at most $4a^2 b_R$. Cauchy–Schwarz also bounds the absolute covariance by $a^2$ at every distance. Define

$$
w_0=w_1=w_2=1,\qquad
w_q=\min(1,4b_{\lfloor(q-1)/2\rfloor})\quad(q\ge3),\qquad
C(d,z)=\sum_{q\ge0}(2q+1)^d w_q<\infty .
$$

There are at most $(2q+1)^d$ sites at distance $q$ from any one site. Summing the covariances, for each row the corresponding measured energy $Q$ satisfies

$$
\boxed{\displaystyle
\operatorname{Var}\!\left(\frac{Q}{4pM}\right)
\le \frac{a^2 C(d,z)}{p^2 M}.}
$$

For $Q/M$ the bound is $16a^2 C(d,z)/M$. Overlapping local energy terms need not commute. The variance uses the square of their sum, with both orders of each pair included. For the homogeneous preparation and controls here, translation invariance after averaging and the same summable bound imply that $M$ times the normalized variance converges to the sum of infinite-volume covariances divided by $p^2$. Chebyshev's inequality and convergence of the means therefore give concentration of the measured fractions around their limiting means at fixed positive $p$ and fixed finite time. The bound can grow rapidly with $|J|T$. It gives no uniform long-time or vanishing-density limit.
