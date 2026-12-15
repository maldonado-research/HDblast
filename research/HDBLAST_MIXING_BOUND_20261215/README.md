# How quickly can three decay channels empty a gas of 160 heavy fermions?

Ricardo Maldonado · HDblast · 15 December 2026 · [Exact checks](bound.py) · [Expansion limits](limits.csv) · [Earlier mixing equations](../HDBLAST_PORTAL_20261215/mixing.md) · [Energy accounting](../HDBLAST_PLASMA_20261215/bound.md)

**A small mass spread can delay energy transfer even if the visible particles scatter rapidly.** Consider an expanding universe initially empty of heavy fermions and visible radiation. An oscillating field supplies heavy particles to 160 species. Only three independent combinations couple directly to the visible sector. The remaining combinations can feed those channels through quantum mixing. Pauli exclusion limits how much coherence can move population through the three channels at any instant.

For a full fractional mass spread $\Delta=10^{-8}$, the scale factor must grow by **more than 3,861** before 99% of the nonhidden energy can be visible under the assumptions below. At $\Delta=10^{-4}$ the corresponding lower bound is 91. These are necessary conditions. Nothing here guarantees 99% visibility at the next integer or even at a finite time. Visibility measures energy and does not require thermal equilibrium.

| Full mass spread | 99% visibility excluded through scale factor | Strongest test in this table |
|---:|---:|---|
| $10^{-1}$ | 12 | Shell capacity |
| $10^{-2}$ | 19 | Shell capacity |
| $10^{-3}$ | 30 | Shell capacity |
| $10^{-4}$ | 91 | Momentum of early shells |
| $10^{-5}$ | 197 | Momentum of early shells |
| $10^{-6}$ | 424 | Momentum of early shells |
| $10^{-8}$ | 3,861 | First crossing of a count threshold |
| $10^{-10}$ | 83,203 | First crossing of a count threshold |
| $10^{-12}$ | 1,792,561 | First crossing of a count threshold |

All entries use the same signed production law, fixed flavour directions and common kinetic mass. In particular **incoming shells can be occupied**, inverse reactions are allowed, and visible particle numbers can change. These features distinguish this calculation from the earlier bound based on conserving the lepton count. The portal width is absent from the estimates because we allow arbitrarily rapid kinetics within the coupled combinations, subject to the assumptions below.

## 1. Assumptions and normalization

Take the [sequence start](../HDBLAST_SEQUENCE_20261215/late.csv) selected in [the script](bound.py), $a_i=1$, $n=\log a$, $H=g m q$, $q_i=20$, $g=5.1\times10^{-7}$ and $\rho_0=3M_{\rm Pl}^2(gm)^2$. Here $m$ is the oscillating field mass. Write $J=a^3\rho_\phi/\rho_0$ for the pressureless field, and $D,V,W$ for heavy, visible and hidden densities times $a^4/\rho_0$. The two radiation components have pressure equal to one third their density. The hidden component has constant $W$, $399<J_i=400-W<400$ and $V_i=D_i=0$. Let $Y=aJ+D+V$. Assume a regular solution with nonnegative components, conservation of energy, an isotropic free gas stress for heavy particles and no other contributions. The flat Friedmann equation and the trace of this stress give

$$
 q=\sqrt{Y+W}/a^2,\qquad J\le dY/da\le Y/a,\qquad
 q_i/a^2\le q\le q_i/a^{3/2},\qquad Y\le aJ_i .
$$

The heavy gas has $N=160$ flavours with common kinetic mass $\mu m$, $\mu=0.01$, and $\kappa=\sqrt{1-4\mu^2}$. Use $1.477<\beta<1.478$ as in the [signed sweep](../HDBLAST_PORTAL_20261215/theorem.md). A comoving shell labelled by $y$ has physical momentum in units of $m$ equal to $p=\kappa y/(2a)$. It crosses the production surface once at $a=y$. Its contribution to comoving number in units $\rho_0/m$ is $\mathrm{tr}(F)\,dC$, with

$$
 dC=\frac{2\kappa^3 y^2}{N\beta}dy,\qquad
 \epsilon=\sqrt{(\kappa y/2)^2+(a\mu)^2},\qquad D=\int\epsilon\,\mathrm{tr}(F)\,dC.
$$

The matrix $0\preceq F\preceq I$ is per spin and charge, with the common factor four in $dC$. The antiparticle sector is taken conjugate with the same occupations. Before the jump let $f_{\rm in}=\mathrm{tr}(F^-)/N$. The source acts only at the shell and obeys

$$
 F^+=(1-2s)F^-+sI,\quad s=1-e^{-\tau},\quad \tau=\frac{\beta J}{\kappa^2a^3 q},\qquad
 J'=-\frac{\kappa^3a^3}{\beta}s(1-2f_{\rm in}),
$$

where a prime denotes $d/dn$. This prescription excludes incoming pair coherence at production.

Use the [three blocks](../HDBLAST_PORTAL_20261215/flavor.md) of sizes $b=54,53,53$ and equally spaced ratios $r_j=1+\Delta[j/(b-1)-1/2]$, $0\le\Delta<2$. In each block a single normalized vector $v_j=\sqrt{r_j/b}$ couples to the visible sector. Let $P$ project onto the three vectors, $Q=I-P$, $f=157/160$. We call the $Q$ combinations dark to this interaction. They have no relation to the hidden radiation $W$. Between jumps, **at each comoving momentum** assume

$$
 d=\mathrm{tr}(QF),\qquad d'=\frac{-i}{gq}\mathrm{tr}(Q[h,F]),\qquad
 h=\operatorname{diag}\sqrt{p^2+\mu^2r_j^2}.
$$

This trace condition follows from the earlier matrix equation. It also permits other bright-sector collisions and inverse processes, and visible scattering, if they preserve the condition and the energy and occupation assumptions. The split masses enter phases and coupling directions. Using one kinetic mass for production and stress is an approximation whose physical error has not been bounded.

## 2. A bound on the rate of mixing

Let $\sigma_b=\|Qhv\|$ in a block, the standard deviation of the energies under the weights $r_j/b$. Compress $F$ to the span of $v$ and $Qhv/\sigma_b$ when $\sigma_b>0$. If $T$ is the trace of this compression, positivity of both $F$ and $I-F$ implies $2|F_{12}|\le\min(T,2-T)\le\min(1,\sqrt T)$. Its contribution to $|d'|$ is at most $2\sigma_b|F_{12}|/(gq)$. The zero-variance case contributes zero.

Set $\rho=0.59$. For $x_j=j/(b-1)-1/2$ let $m_k$ be the unweighted average of $x_j^k$. Symmetry and direct finite sums give $m_2=(b+1)/[12(b-1)]$ and $5m_4-9m_2^2=-m_2/(b-1)^2$. Under the coupling weights,

$$
 \mathrm{Var}(r)=\Delta^2 m_2-\Delta^4m_2^2,\qquad
 \mathrm{Var}(r^2)=4\Delta^2 m_2+\Delta^4(5m_4-9m_2^2).
$$

Since $4m_2<\rho^2$ and energy is Lipschitz in $r$ and $r^2$ with constants $\mu$ and $\mu^2/(2p)$, respectively, the pairwise difference formula for variance yields

$$
 \sigma_b\le\rho\Delta\min\left(\frac{\mu}{2},\frac{\mu^2a}{\kappa y}\right),\qquad
 |d'|\le\frac{\max_b\sigma_b}{gq}\min(3,\sqrt{3\,\mathrm{tr}(F)}).
$$

This is a bound on motion between subspaces even if bright populations are constantly removed or replenished. A large decay width cannot by itself violate it.

## 3. The signed jump and all crossed shells

At a jump write $d^-=\mathrm{tr}(QF^-)$ and $b^-=\mathrm{tr}(PF^-)$. Directly,

$$
 d^+-f\,\mathrm{tr}(F^+-F^-)=[1-2s(1-f)]d^-+2fs b^-\ge0 .
$$

The trace jump integrated with $dC$ is $-2\,dJ$. If $U$ is the dark count on shells $1\le y\le a$, integration therefore gives

$$
 U\ge2f(J_i-J)-L,\qquad L\ge\int_1^a\frac{dx}{x}\int_1^x|d'(y,x)|\,dC(y).
$$

Here $L$ denotes any upper bound on cumulative loss. At $V/Y\ge0.99$ we must have $J+\mu U\le0.01J_i$ since $D\ge a\mu U$. Consequently

$$
 L\ge(2f-1)J_i+(100-2f)J>384 .
$$

Thus zero spread forbids the target. Two ways to bound $L$ at nonzero spread follow.

* **Capacity.** Use the factor 3, the momentum bound on $\sigma_b$ and $q\ge q_i/a^2$. The inner integral of $y\,dy$ is $(x^2-1)/2$. This gives $L\le \rho\kappa^2\mu^2\Delta(3a^5-5a^3+2)/(5N\beta g q_i)$, with prefactor below 0.0049 before $\Delta$.
* **Energy.** Use the square-root bound and Cauchy–Schwarz. The integral of $\sqrt{\mathrm{tr}(F)}/y$ against $dC$ is at most $\sqrt D$ times the square root of $\int_1^a dC/(y^2\epsilon)\le4\kappa^2\operatorname{asinh}(\kappa/(2\mu))/(N\beta)$. Use $\sqrt D/q\le a^2$ and integrate. This yields $L\le 2\rho\mu^2\sqrt{\operatorname{asinh}(\kappa/(2\mu))}\,\Delta(a^3-1)/(g\sqrt{3N\beta})\le18.7\Delta(a^3-1)$.

## 4. Isolating particles produced early

The all-shell bound charges a possible loss even to modes far out in momentum that have barely been populated. For $\Delta\le10^{-4}$ we can instead prove substantial production by $a=16$ and then keep only those shells.

**Refill before a crossing.** Before a shell at $y$ crosses, its dark occupation starts at zero. Integrate the momentum bound up to $y$, using $a/y\le1$, $\rho<1$ and $1/q\le a^2/q_i$. At most three bright combinations can be full. Thus for $1\le y\le16$,

$$
 f_{\rm in}\le\frac3N+\frac{3\mu^2\Delta(y^2-1)}{2N\kappa g q_i}<0.025.
$$

**Field remaining.** Put $t=a^{3/2}$. Since $q\le q_i/t$, the optical depth is at least $z=\beta J/(\kappa^2 q_i t)$. Using this lower bound directly in the increasing function $1-e^{-\tau}$ and then the exponential series gives $s\ge zR(z)$ for $R(z)=(1+z/2)/(1+z+z^2/2)$. In particular $J$ is nonincreasing up to 16, and while positive it obeys

$$
 -\frac{d\log J}{dt}\ge\frac{2\kappa\cdot0.95}{3q_i} R(z).
$$

The same upper estimate on $J$ holds if it reaches zero. Since $R$ decreases, an upper bound on $J$ and the left endpoint of a time step give a lower rate $\lambda$ on the whole step. Starting from 400, update the upper bound by division by $1+\lambda/4$ for 252 quarter steps from $t=1$ to 64. The [rational calculation](bound.py) rounds upward to the next millionth at each step and gives $J(16)<111$.

**Tracking only $1\le y\le16$.** For $a\ge16$ let $U_*$ be the dark count on these shells. The jump estimate gives

$$
 U_*\ge 2f[J_i-J(16)]-L_* >565.2-L_* .
$$

At 99% visibility this count cannot exceed $J_i<400$. A cumulative loss bound of 165 or less therefore excludes the target. For $a<16$ the same conclusion follows by retaining $J(a)$ and using the all-shell budget. No constraint on the sign of the field transfer after 16 is required.

**Three estimates of loss.**

1. Integrating the capacity bound only up to $\min(x,16)$ in shell label replaces $3a^5-5a^3+2$ by
   $G(a)=3z_*^5-5z_*^3+2+5(z_*^2-1)(a^3-z_*^3)$, where $z_*=\min(a,16)$. This is the integral of $15x^2[\min(x,16)^2-1]$ from 1 to $a$.
2. Alternatively use $\sigma_b\le\rho\mu\Delta/2$ and the full shell volume out to 16 throughout. The rate in $n$ is bounded by $C_*\Delta/q$ with $C_*=[2(16^3-1)/(3N\beta)]\,3\rho\mu/(2g)<200520$. Thus $L_*\le5013\Delta(a^2-1)$.
3. The second estimate ensures $U_*(16)>400$ for $\Delta\le10^{-4}$. Up to the first subsequent time $U_*=400$, we have $D\ge a\mu U_*\ge4a$, hence $q\ge2a^{-3/2}$. This last bound holds also before 16 by $q\ge20/a^2$. There is no further jump in the tracked shells, so their integrated count is continuous after 16. Up to a first contact, $L_*\le C_*\Delta\int_1^a\sqrt{x}\,dx/2 <66840\Delta a^{3/2}$ for positive spread. Hence **$\Delta a^{3/2}\le0.0024$ excludes 99% visibility** on this small-spread branch. The inequality precludes even a first contact by that time.

For estimates 1 and 2 a further improvement holds. The field can lose at most $(a^3-1)/(3\beta)$ by capacity. Hence $Y(10)\ge10J_i-[(10^4-1)/4-9]/(3\beta)>58^2$. Use $q\ge58/a^2$ from then on. For either $G(a)$ or $a^2-1$, write $\mathcal R_{B}(a)=B(a)$ up to 10 and $B(10)+(20/58)[B(a)-B(10)]$ thereafter. The first two sufficient exclusion tests use $0.0049\Delta\mathcal R_{G}(a)\le165$ or $\Delta\mathcal R_{a^2-1}(a)\le0.032$. The table takes the strongest integer limit among the tests. The certified mass-spread conditions apply separately at every value up to the indicated scale factor.

## 5. Interpretation and checks

The earlier [independent-width vacuum comparison](../HDBLAST_PORTAL_20261215/runs.csv) at rest width divided by mass $10^{-4}$ reaches 99% near $\ln a=4.33$, or $a\approx76$. The shared-channel prescription at $\Delta=10^{-4}$ cannot do that by 91. The two calculations make different assumptions about which flavour combinations decay. The bound does not rule out an independent set of decay channels or the [eventual transfer result](../HDBLAST_PORTAL_20261215/mixing.md) at nonzero spread.

The result can fail if interactions rotate the coupled directions, redistribute dark momentum, convert dark pairs through other channels, or change the production jump, phase Hamiltonian or expansion law. Even a small change of the Hamiltonian deserves attention at tiny mass splitting. [Boyanovsky](https://arxiv.org/abs/1409.4265) discusses interference through shared final states. A [recent quasi-Dirac model](https://arxiv.org/abs/2610.20729) illustrates how thermal contributions can affect splittings, and [quantum kinetic work with three right-handed neutrinos](https://arxiv.org/abs/2609.28457) treats a different particle content. These studies supply context. They provide no empirical validation of the 160-species model.

Run **python3 -I -B bound.py** from this directory with the sibling sequence table available. All numerical inequalities supporting the table use rational arithmetic. The logarithm estimate follows from $\operatorname{asinh}(\kappa/(2\mu))=\log[(1+\kappa)/(2\mu)]<\log100<4.61$ by a positive exponential partial sum. The code checks that each recorded integer passes and the next integer fails all the listed sufficient tests. This finite set of comparisons supplies no upper bound on the actual time.

The [independent audit](audit.py) uses the Python standard library. Run **python3 -I -B audit.py**. It integrates the polynomial bounds by exact Boole quadrature and checks all nine reported integers and their successors. It also evaluates the dispersion variance by pairwise sums and tests the cumulative loss numerically at two quadrature orders. For this extra comparison one can interpolate the dispersion bounds. Put $w=p^2/(p^2+\mu^2)$. In $\mathrm{Var}(h)(p^2+\mu^2)/\mu^4$ each squared difference is

$$
 \frac{(r_i^2-r_j^2)^2}{[\sqrt{w+(1-w)r_i^2}+\sqrt{w+(1-w)r_j^2}]^2}.
$$

This function is convex in $w$, since the bracket is positive concave and the inverse square is decreasing convex. At the two endpoints the weighted variances reduce to $\mathrm{Var}(r)$ and $\mathrm{Var}(r^2)/4$. Therefore $\sigma_b\le\rho\Delta\mu^2/(2\sqrt{p^2+\mu^2})$ throughout. With this bound the audit estimates an integrated loss ceiling of 145.83 rounded up to two decimals for $\Delta=10^{-8}$ at 3,861. This quadrature is a numerical check. The table relies on the rational tests.

This AI-assisted model calculation has not received external peer review. It does not measure a visible temperature or establish thermalization, an initial blast or extra dimensions.
