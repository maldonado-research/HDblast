# What changes when a pair can separate in three dimensions?

HDblast · Mathematical working note · [Rational checks](cubic.py) · [Two-slab Hamiltonian](mobile_bounds.md)

Give each labeled pair its own simple cubic lattice of relative positions. At hopping $J=0.020$ the two environment chains remain localized for every gap between the slabs and every incident packet in $[4.999,5.001]$. Yet there is positive probability that **both pairs separate freely**. Hopping at least $0.019985$ already suffices for this conclusion.

At $J=0.020$ the **same bandwidth and contact mean** correspond to hopping $j=0.060$ in the earlier half-line model. That model admits a traveling environment wave over part of the window. The difference arises because a conversion samples the spectral measure at one site, and that measure affects how tightly the source binds.

| Energy $E$ | An outgoing channel exists at $E$ for $0<J\le$ | Both environment tails decay exponentially at energies $\le E$ for $J\ge$ |
|---:|---:|---:|
| 4.999 | 0.019280 | 0.019295 |
| 5 | 0.019624 | 0.019640 |
| 5.001 | 0.019970 | 0.019985 |

Both columns hold at every finite gap including zero. The first places $E$ strictly inside an outgoing continuum with one traveling environment wave, the other pair separating and the source bound. The probability that an incident packet excites this channel remains undetermined. The right column excludes *any* long-range propagation in either environment coordinate within the specified spectral subspace. Neither bound identifies an exact critical hopping.

## A point of conversion on a cubic lattice

Keep the source on the line with kinetic energy $T=-\partial_x^2/20$. Slabs $A=[0,L]$ and $B=[L+d,2L+d]$ have $L=9.7$ and gap $d\ge0$. A donor has space $\mathbb C|D\rangle\oplus\ell^2(\mathbb Z^3)$ with contact vector $|o\rangle$ at the origin of the second summand. Use the adjacency operator $\mathcal A$ with six nearest neighbors and set

$$
 K_J=J(6I-\mathcal A),\qquad b=0\oplus(K_J-\delta),\qquad
 \delta=1/8,\qquad X=|D\rangle\langle o|+|o\rangle\langle D|.
$$

Each donor has a separate environment chain $h$ on sites $n\ge0$ with unit bonds and diagonal $1/8,65/8,65/8,\ldots$. Write $R=2|0\rangle\langle0|-I$. The chain ground state $g_n=\sqrt{63/64}(-1/8)^n$ has energy zero. Its continuum is $[49/8,81/8]$. The full Hamiltonian is

$$
 H=T+\sum_{i=A,B}\left(b_i+h_i+\chi_i X_iR_i\right),
$$

where $\chi_i$ is the slab indicator. The prepared incident state has both donors in $D$, both environments in $g$ and a right-moving source. The [incoming wave operator argument](mobile_bounds.md) applies since all internal operators are bounded at each fixed $J$. Each pair has a three-component separation. This choice leaves out exchange between donors, a common field, motion of the pair centers and any change of the source geometry.

With normalized Fourier measure $dk/(2\pi)^3$ on $[-\pi,\pi]^3$, the contact vector is the constant one. Write $\mu_J$ for the probability law of

$$
 \epsilon(k)=2J\sum_{\ell=1}^3 (1-\cos k_\ell).
$$

Its band is $[0,12J]$, its mean $6J$ and its variance $6J^2$. The conversion couples only to the closed span of functions of $\epsilon$ in this Fourier space. That subspace contains the contact vector and reduces the free kinetic operator. Thus integration against a scalar contact measure includes all the angular multiplicities relevant to this coupling. A different conversion profile can change this reduction and the resulting probabilities.

## The local return function and the active level

Define the Green function below the kinetic band by

$$
 G_J(s)=\langle o,(s+K_J)^{-1}o\rangle
 =\int\frac{d\mu_J(\epsilon)}{s+\epsilon}
 =\int_0^\infty e^{-(s+6J)t} I_0(2Jt)^3\,dt,\qquad s>0 .
$$

The last equality follows by averaging the three independent factors $e^{2Jt\cos k_\ell}$, with $I_0$ the modified Bessel function. For exact arithmetic let $w=s+6J$. Odd walks cannot return to their start. A closed walk of length $2n$ has equal counts of positive and negative steps on each axis, so

$$
 G_J(s)=\frac1w\sum_{n\ge0} M_{2n}(J/w)^{2n},
 \qquad
 M_{2n}=\sum_{a+b+c=n}\frac{(2n)!}{(a!b!c!)^2}.
$$

After $n=N$ the omitted part lies between zero and $\rho^{N+1}/[w(1-\rho)]$, where $\rho=(6J/w)^2$, since $M_{2n}\le6^{2n}$.

For either sign $\sigma=\pm1$ the active operator $b+\sigma X$ has at most one level below $-\delta$. Removing the donor leaves $K_J-\delta\ge-\delta$. With donor amplitude one, the equation at such a level $-C$ reads

$$
 C=G_J(C-\delta),\qquad
 u_\sigma=(1,-\sigma(C-\delta+K_J)^{-1}|o\rangle)/\sqrt{1+D},
 \quad D=\int\frac{d\mu_J(\epsilon)}{(C-\delta+\epsilon)^2}.
$$

Here $u_\sigma$ is normalized. The right side of the scalar equation decreases strictly with $C$, so opposite signs at two trial values enclose a unique root. A root above $\delta$ exists exactly when $G_J(0+)>\delta$. The integral at zero is finite in three dimensions for $J>0$, since $\epsilon(k)\sim J|k|^2$. The bounds below use roots only at specific benchmark hoppings. Increasing $J$ thereafter increases the kinetic forms.

### An exact comparison at equal bandwidth

Let $j$ denote hopping on the earlier Dirichlet half-line. Its contact measure has density $\sqrt{\epsilon(4j-\epsilon)}/(2\pi j^2)$, mean $2j$ and variance $j^2$. Taking $j=3J$ matches both bandwidth and mean. The cubic contact variance is then two thirds of the half-line value. A stronger ordering holds at **every** $s>0$.

$$
 G^{\rm cube}_{j/3}(s)<G^{\rm half}_j(s),\qquad j>0 .
$$

To see this, center both measures at $2j$. All odd moments vanish. The half-line even moment of order $2n$ equals $j^{2n}\binom{2n}{n}/(n+1)$ by the semicircle integral. The ratio of cubic to half-line moments is

$$
 (n+1)\sum_{a+b+c=n} p_{abc}^2,\qquad
 p_{abc}=\frac{n!}{3^n a!b!c!}.
$$

The $p$ sum to one and their maximum $m_n$ occurs at counts differing by at most one, by shifting a unit from a larger to a smaller count. Put $t_n=(n+1)m_n$. Direct division gives

$$
 t_{3r+1}=t_{3r+2}=\frac{3r+2}{3r+3}\,t_{3r},\qquad
 t_{3r+3}=\left(1-\frac1{(3r+3)^2}\right)t_{3r}.
$$

Thus $t_0=1$ and $t_n<1$ for $n>0$. This bounds the ratio strictly below one. The convergent expansion of $1/(s+\epsilon)$ about $2j$ has positive coefficients at every even order, proving the Green function comparison.

**Consequences for the complete interaction.** Replacing a half-line donor by the matched cubic donor cannot lower the spectral bottom. To prove it, write the remaining operator as $A$ on all other coordinates, including this donor's environment, and its conversion factor as $V=\chi R$ or $-\chi$. For energy $\lambda$ strictly below the original bottom one has $\lambda<\inf\sigma(A)-\delta$ by trials supported purely in the daughter sector with kinetic energy approaching zero. The daughter block is therefore strictly positive after subtracting $\lambda$. Completing the square in that block reduces positivity to

$$
 A-\lambda -V G(A-\delta-\lambda)V\ \ge\ 0 .
$$

The spectral calculus gives a smaller subtracted term for the cubic donor, even if $A$ and $V$ fail to commute. Apply this argument one donor at a time and let $\lambda$ approach the original bottom. It covers the isolated residual slab and the two-slab residual operator with the other environment retained. The latter sets the bulk environment threshold below. This ordering of spectral bottoms implies no monotonicity of scattering probabilities.

A related comparison holds between whole lattices $\mathbb Z^p$ at fixed bandwidth $4j$, with hopping $j/p$. Kinetic energy is then the sample mean of $p$ independent copies of $2j(1-\cos k)$. The mean for $p+1$ is the average of its $p+1$ leave-one-out means. Strict convexity of $1/(s+\epsilon)$ and averaging show that the Green function decreases with dimension. The Dirichlet half-line is a different contact measure, which is why its comparison above required a separate proof.

## When an environment wave is available

Consider the chain of A far from its endpoint, where $R_A=-I$, and let the B pair move far from its origin. Put B's environment in its ground state. The residual source and A donor have operator

$$
 H_{\rm slab}=T+b-\chi_A X,\qquad \beta=\inf\sigma(H_{\rm slab}).
$$

The free threshold is $-\delta$. The slab term is compact after the free resolvent by local spatial compactness and the finite internal rank of $X$. In the range of the availability benchmarks the trial below gives a bound mode $\beta<-\delta$. The continuum with that mode, the A wave and the separating B pair spans

$$
 [E_*,E_*+4+12J],\qquad E_*=49/8+\beta-\delta=6+\beta .
$$

Since $\beta\ge-1-\delta$, the upper edge is above the incident window. The lower edge is nondecreasing in $J$ by form order.

At each left-column benchmark let $u_-$ be the active unit vector. Its expectation of $b$ outside the slab is nonpositive. Indeed the decreasing weight $(C-\delta+\epsilon)^{-2}$ biases the average kinetic energy downward from $6J<\delta$, as follows by integrating the product of opposite-signed differences of energy and weight over two independent samples.

Set $q=0.3098$, $b_0=C-q^2/20$. Use $u_-$ times $\cos(qx)$ measured from the slab center, matched at both faces to exponential tails of rate $\sqrt{20b_0}$. In $20(H_{\rm slab}+b_0)$ the trial form is at most

$$
 2\cos^2(qL/2)\left[\sqrt{20b_0}-q\tan(qL/2)\right]<0 .
$$

In fact $C<1.006$ and $0<\pi/2-qL/2<0.0683$, giving $q\tan(qL/2)>4.5>\sqrt{20b_0}$. The closed-walk bounds give $C>6-E+q^2/20$ at each left-column row. Thus $\beta<-b_0$ and $E_*<E$.

At the matched half-line value $j=0.060$, the contact recurrence gives $C(C-\delta)=(1-jC)^2$, with $jC<1$. The same trial works because $2j<\delta$ and $1.0038<C<1.006$. Hence $E_*<5.001$ there. The cubic exclusion proved below applies at $J=0.020$.

To see that the stated continua support outgoing packets in the full Hamiltonian, take a product of the bound mode, a smooth A packet for the constant bulk Dirichlet chain and a smooth B relative packet, supported away from stationary momenta, with B's chain in $g$. The comparison chain includes site zero with the bulk diagonal. Under free comparison evolution the mismatch consists of terms supported at A's chain endpoint or B's contact site. Their norms are bounded by constants times the respective endpoint amplitudes. Repeated integration by parts in momentum makes both time integrable. Cook's argument gives an isometric outgoing map on these products, extending by density. The same construction works with labels exchanged. It leaves the incident overlap undetermined.

## Exclusion for every gap

At $n_A\ge1$ the diagonal block is $65/8+K$ with identity bonds in the A environment direction, where

$$
 K=T+b_A+b_B+h_B-\chi_A X_A+\chi_B X_B R_B.
$$

It suffices that $49/8+K\ge E+\eta$ with $\eta>0$. Reflection and exchange give the other chain. The elementary pointwise bound $K\ge-C-\delta$ already works at $J=0.08/3$ and $J=0.08$. To reach the right column of the first table we prove the stronger estimate

$$
 K\ge -C-\delta+\varepsilon,\qquad \varepsilon=0.004758,
 \tag{1}
$$

at the three right-column benchmarks and at $J=0.020$. All have $J\ge0.019$ and $C>1.0037$. Once a lower bound on $K$ is established at one hopping, it holds at every larger hopping by form order.

### A penalty on each slab face

Drop $h_B\ge0$ and then split $R_B$ into its sign sectors. A donor phase change reduces both active signs to the same one without changing $b$. Write $P=|u_-\rangle\langle u_-|$, $g_{\rm s}=b+\delta$ on an inactive donor, and $e$ for its spectral variable. It equals $\delta$ on $D$ and $\epsilon(k)$ on a converted pair. In the form $20(K+C+\delta-\varepsilon)$ the kinetic part is $-\partial_x^2$. The free regions and the orthogonal complement of the active level inside a slab have potential at least

$$
 20(C-\delta-\varepsilon)\ge a^2,\qquad a=4.18 .
$$

On the active level the potential is $20(e-\varepsilon)$. Each exterior contributes at least $a$ times the squared norm of its boundary value by completing the square. Move inward across a slab, fixing the trace at the face next to the gap. On the active complement the penalty remains at least $a$. On the active level use the following lower bound on the penalty.

$$
 d(e)=
 \begin{cases}
 -4.1 & 0\le e<0.005,\\
 0 & 0.005\le e<0.05,\\
 0.95 & 0.05\le e.
 \end{cases}
$$

For the lowest bin use $-q_0^2=-20\varepsilon$ throughout. With Robin penalty $a$ at the outer face, the positive solution is proportional to $\sin(q_0x+\arctan(q_0/a))$, where $x$ runs inward from that face. Its phase at $L$ is below $\pi$. Completing the square against its logarithmic derivative bounds the form at the inner trace by $q_0\cot(q_0 L+\arctan(q_0/a))>-4.1$. Indeed $q_0<0.308481$ and $\pi-q_0(L+1/a)>q_0/4.1$. For the middle bin the potential is nonnegative. For the high bin it exceeds $0.95^2$, so the last bound follows by a square completion with rate $0.95$.

Put $F=aI-d(g_{\rm s})$. For the two slabs including their exteriors, the respective inner-face penalties are bounded below by

$$
 D_A=aI-P\otimes F,\qquad D_B=aI-F\otimes P.
$$

The gap can be any length. Its form plus the left trace penalty $D_A$ dominates the same penalty at the right trace. To see this, complete the square with $v'-D_Av$ on the gap. The remainder contains $a^2I-D_A^2\ge0$. Thus only $D_A+D_B\ge0$ remains to be checked.

### Resolving the low-energy part of the contact

The nonzero part of $P\otimes F+F\otimes P$ can be bounded on a one-donor space. Let $u=u_-$ and $v=\sqrt F\,u$. The map $Z(f,h)=u\otimes\sqrt F f+\sqrt F h\otimes u$ has $ZZ^*=P\otimes F+F\otimes P$. Its $Z^*Z$ has diagonal blocks $F$ and off-diagonal blocks $|v\rangle\langle v|$. Taking the sum and difference diagonalizes those blocks. Hence $D_A+D_B\ge0$ is equivalent to $F+|v\rangle\langle v|\le2aI$. Since $2aI-F>0$, it suffices to show

$$
 \left\langle u,\frac{a-d(g_{\rm s})}{a+d(g_{\rm s})}u\right\rangle\le1 .
 \tag{2}
$$

The three possible ratios are $103.5$, $1$ and less than $0.63$. The first two bins contain only daughters. By Cauchy–Schwarz $D\ge C^2$ in the active normalization, so their probability in $u$ is bounded by their contact mass times

$$
 \frac{1}{(C-\delta)^2(1+C^2)}<0.65 .
$$

For $y>0$ the global inequality $\epsilon(k)\ge 4J|k|^2/\pi^2$ gives

$$
 \mu_J([0,y))\le\frac{\pi}{6}\left(\frac{y}{4J}\right)^{3/2}.
$$

This is below $0.28$ at $y=0.05$. At $y=0.005$ the corresponding momenta satisfy $|k|<1$. The Taylor bound $2(1-\cos t)\ge t^2-t^4/12$ then yields $\epsilon(k)\ge(11/12)J|k|^2$, so the smaller mass is at most $(12y/(11J))^{3/2}/(6\pi^2)<0.0026$. The left side of (2) is therefore below

$$
 0.63+0.65\left[103.5(0.0026)+0.37(0.28)\right]<0.88.
$$

This proves (1). Keeping the spectator energy in the trace estimate allows a large negative penalty only where the contact has little weight.

### Uniform probability estimates

The walk series gives $C<6-E+\varepsilon$ at every right-column benchmark. Thus $\eta=6-C+\varepsilon-E>0$ there. At the two higher hopping examples below, set $\varepsilon=0$ for the elementary bound. Let $z+z^{-1}=2+\eta$ with $0<z<1$. For every normalized vector of spectral support at most $E$, the [subspace tail argument](mobile_bounds.md) gives

$$
 \sup_{t\in\mathbb R}\Pr_t(n_A\ge N\ \text{or}\ n_B\ge N)
 \le \frac{2z^{2N}}{1-z^2}.
$$

In brief, if $Y_n$ takes an A chain component on the subspace and $H_{\le E}$ denotes the restricted Hamiltonian, then $(65/8+K)Y_n-Y_nH_{\le E}=-Y_{n-1}-Y_{n+1}$ for $n\ge1$. Integrating the derivative of $e^{-t(65/8+K)}Y_ne^{tH_{\le E}}$ from zero to infinity bounds $(2+\eta)\|Y_n\|$ by $\|Y_{n-1}\|+\|Y_{n+1}\|$. On $0,\ldots,M$ comparison with $z^n+z^{M-n}$ and then $M\to\infty$ gives $\|Y_n\|\le z^n$. Sum the squares for each chain and use the union bound.

| Minimum $J$ | Active $C$ at that minimum | Lower bound on $\eta$ at 5.001 | Sufficient $N$ for both tails together below $10^{-6}$ |
|---:|---:|---:|---:|
| 0.019985 | $(1.00375618,1.00375619)$ | 0.0000018 | 7620 |
| 0.020 | $(1.00371278,1.00371279)$ | 0.000045 | 1405 |
| $0.08/3$ | $(0.98472360,0.98472361)$ | 0.014276 | 68 |
| 0.08 | $(0.85195623,0.85195624)$ | 0.147043 | 20 |

The estimates control environment indices in the infinite system. They supply no error bound for replacing a chain by a finite numerical grid.

## Both pairs can escape in their relative coordinates

Fix a finite gap, $J>0$, and a nonempty subset of the two donors. For **every** normalized incident energy packet in $[4.999,5.001]$, the chosen donors can convert and separate freely, with the remaining donor if any still in $D$, both environments in $g$, and the source transmitted or reflected. Each of these mutually exclusive free outcomes has positive probability. There is no useful lower bound on the size from this argument.

Here are the changes needed in the [one-pair stationary argument](production.md) and [multiple-conversion proof](multiple.md).

**Profiles.** For each selected pair choose a real nonnegative smooth profile $\phi_i$ of unit norm in $L^2(dk_i/(2\pi)^3)$ on a small momentum box. Choose the boxes with $\sum_i(\epsilon(k_i)-\delta)<4.999$ by a uniform margin. Keep them away from points at which the full group velocity $2J(\sin k_1,\sin k_2,\sin k_3)$ vanishes. These choices are possible arbitrarily near zero. The contact overlap is $h_i=\int\phi_i\,dk_i/(2\pi)^3>0$.

**Scattering element.** For a transmitted or reflected free wave use source wave number $\pm\sqrt{20(E-\sum_i(\epsilon_i-\delta))}$ and energy normalization $1/\sqrt{2\pi |v|}$ with source velocity $v$. The speed stays positive in magnitude. Smooth energy packets decay rapidly on the finite slabs by integration by parts in total energy uniformly over the boxes. The internal operator is bounded at fixed $J$. Consequently the wave operators, scalar stationary boundary formula and boundary uniqueness argument of the one-pair proof apply with the new measure. It remains to exclude an identically zero analytic amplitude.

**Transmission.** With $m$ selected donors the first contributing term requires $m$ flips. For transmission at $z=r+i$ let $k=\sqrt{20z}$. The free resolvent on the finite interaction span has leading kernel $10i\,e^{ik|x-y|}I/k$ and a uniform $O(|k|^{-2})$ remainder. The unique left-to-right order has constant net phase. Any backward step gives a factor $O(|k|^{-1})$ after spatial integration. Including the exterior waves, the transmission multiplier continued into the upper half-plane has leading term

$$
 \left(\frac{-10i}{k}\right)^m
 \prod_{i\ {\rm selected}}\left(L\,\frac{31}{32}\,h_i\right)
 + O(|k|^{-m-1}).
$$

Here $31/32=\langle g,Rg\rangle$. The coefficient is nonzero.

**Reflection.** For reflection at $z=-r$ below both spectra put $\kappa=\sqrt{20r}$ and let $a_f$ be the start of the farthest selected slab. After removing the two plane-wave normalization factors as in the reflection proof, the leading term of the transition matrix element is

$$
 \left(\frac{-10}{\kappa}\right)^{m-1}
 \frac{e^{-2\kappa a_f}}{2\kappa}
 \left[2^{m-1} L^{m-1}
 \prod_{i\ {\rm selected}}\left(\frac{31}{32}\,h_i\right)+o(1)\right].
$$

The free kernel is $10e^{-\kappa|x-y|}[I+O(\kappa^{-1})]/\kappa$. All shortest orders go out to the farthest slab and return, with identical signs. Every higher order visits that slab, retains its exponential factor and costs at least one additional inverse power of $\kappa$. These estimates are at fixed finite gap.

**Separation.** Boundary uniqueness therefore gives a nonzero multiplier almost everywhere in the energy window for each tested profile and source sign. Integration against any normalized incident density gives positive outgoing probability. To locate the pairs in space, take $c_i>0$ below the minimum group speed on a box. In the Fourier integral for $|r_i|\le c_i t$ the phase gradient $r_i-t\nabla\epsilon(k_i)$ has magnitude bounded below by a positive multiple of $t$. Repeated integration by parts dominates the $O(t^3)$ lattice sites there. The free source also leaves both slabs with a speed margin. Approximation by smooth packets and the outgoing wave operator transfer this lower bound to the simultaneous escape event, as in the multiple-pair argument.

The support statement extends to every open allowed momentum box by choosing a smaller box with speed and energy margins. It does not establish isotropy of a velocity distribution. At finite momenta the dispersion has only cubic symmetry.

## The low-energy power in a separate first-passage experiment

For a point contact in $\mathbb Z^p$ the mass below a small energy $y$ is asymptotic to the volume of $|k|<\sqrt{y/J}$ divided by $(2\pi)^p$. Locally one can change variables to $u_\ell=2\sqrt J\sin(k_\ell/2)$, so $\epsilon=|u|^2$ and the Jacobian for $dk$ at zero is $J^{-p/2}$. Hence

$$
 \frac{d\mu_J}{d\epsilon}\sim
 \frac{\epsilon^{p/2-1}}{(4\pi J)^{p/2}\Gamma(p/2)}.
$$

In three dimensions this gives $\sqrt\epsilon/(4\pi^2 J^{3/2})$. The earlier half-line endpoint has $\sqrt\epsilon/(\pi j^{3/2})$. Their **powers coincide**, since the half-line sine transform suppresses low momenta at the endpoint. The cubic to half-line ratio of leading coefficients is $3\sqrt3/(4\pi)$ at $j=3J$, or $1/(4\pi)$ at identical hopping.

Let $\Delta$ be the excess energy above an isolated environment opening with zero spectator kinetic energy. In a separate sequential model suppose the first transmitted weight per contact measure tends uniformly to $A_0>0$ on a shrinking open interval $0<\epsilon<\Delta$. Suppose the next, isolated encounter sends a fraction $B_0\sqrt{x}[1+o(1)]$ into a specified environment mode when $x=\Delta-\epsilon\downarrow0$, with $B_0>0$. The freely separating spectator retains its kinetic energy in that encounter, so the mode probability is an integral against $d\mu_J$. Its power is $\Delta^{(p+1)/2}$ by the substitution $\epsilon=\Delta y$. In three dimensions the available mass and actual mode probability are respectively

$$
 W\sim \frac{A_0}{6\pi^2J^{3/2}}\Delta^{3/2},
 \qquad
 P_{\rm mode}\sim\frac{A_0B_0}{32\pi J^{3/2}}\Delta^2 ,
$$

using $\int_0^1\sqrt{y(1-y)}\,dy=\pi/8$. These laws assume fixed $J>0$ and nonzero regular edge weights. Channel zeros, angular filtering or coherent returns require a fresh calculation. No sequential probability is used in the two-slab proof.

## Reproduce the numerical inequalities

Run `python3 -I -B cubic.py` with Python 3 and the standard library. The script bounds the walk series through $n=20$ with a geometric remainder and uses rational inequalities throughout. It verifies the active binding intervals, the spatial trial, the penalty and volume bounds, all six threshold comparisons, the matched half-line trial and the tail estimates. The operator and scattering arguments above are mathematical claims for review. The calculation supplies no continuum scattering error estimate, no probability of exciting an available environment wave and no thermal or cosmological prediction.
