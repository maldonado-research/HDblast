# Does moving newly produced particles into other states increase the yield?

[Overview](README.md) · [Time bounds](redistribution.py) · [Direct evolution](scatter.py) · [Underlying model](window.md)

**Initially, the total yield decreases in this coherent model.** Two daughter fermions can scatter into a fresh pair of fermion species and back. The new states acquire particles, yet fewer donors convert on average. At leading order the reduction in the total pair count is **one fifth** of the mean number of redirected fermions. This prediction concerns two distinguishable incoming families and a specific initially empty channel. It is not a rule for collisions in a thermal plasma.

## 1. Setup and normalization

Take two independent copies of the flat [model](window.md), both in B or both in F, with distinct species $a_i,b_i,c_i$ for $i=1,2$. Write $A=A_1+A_2$, where each $A_i$ destroys a donor and creates its two daughters. Introduce empty fermion species $d_1,d_2$ and a reversible two-body interaction $S=R+R^\dagger$,

$$
 R=\frac{\lambda}{V}\sum_{p+r=u+v}
 \sqrt{P_{3/4}(p)P_{3/4}(r)n(u)P_{7/4}(v)}
 \ d_{1,u}^\dagger d_{2,v}^\dagger c_{2,r}c_{1,p}.
$$

The one-dimensional profiles in [window.md](window.md) are multiplied over axes. Include all supports in the union of the two interactions. In particular, in F the inverse scattering can reach $c$ modes outside the narrow production band. Momentum is exactly conserved. Choose constant daughter energies such that the $d$ species have the same energies as their corresponding $c$ species. With donor energies equal to the sums of their daughter energies, both interactions commute with the free Hamiltonian. The time-independent generator in the interaction picture is $H=A+A^\dagger+S$.

On the evolving input $N=N_{b_1}+N_{b_2}=N_{c_1}+N_{c_2}+D$ counts net produced pairs, where $D=N_{d_1}+N_{d_2}$ counts individual redirected particles. Total donors plus $N$ is constant. The two processes obey both energy and number constraints in this resonant setup. Define
$$
 \delta Y=\frac{\langle N\rangle_S-\langle N\rangle_{S=0}}{2fV},\qquad
 Z=\frac{\langle D\rangle_S}{2fV}.
$$
Count particles present at the time of measurement. A redirected pair that scattered back no longer contributes to $D$.

## 2. The first scattering term

Fix a pure donor input $\psi$ and put $v=A\psi$, $w=A^2\psi$, $K=\|Sw\|^2$. The interaction $S$ preserves $N$ and vanishes on the accessible zero- and one-pair sectors. The first amplitude with redirected particles is $it^3 Sw/6$ and carries two units of $D$. Its contribution to $\langle D\rangle$ is $Kt^6/18$.

For the total count, in addition to that probability one must keep return amplitudes. The two-pair sector has its original leading term $-t^2w/2$ and a new term $t^4S^2w/24$. The one-pair sector has $-itv$ and a new term $-it^5A^\dagger S^2w/120$. Terms with a single scattering end with different $D$ from the unscattered amplitude. No other paths with two scatterings contribute at this order since at least two pairs must be present before the first scattering. Including the count in each sector gives

| Contribution to the total | Coefficient multiplying $Kt^6$ |
|---|---:|
| Redirected two-pair probability | $1/18$ |
| Interference in the original two-pair sector | $-1/12$ |
| Interference after recombination to one pair | $1/60$ |
| Sum | $-1/90$ |

Conjugation by $(-1)^{N+N_{d_1}}$ flips the sign of $H$, preserves the observables and fixes the initial state. Odd powers vanish exactly.

Only the cross term $2A_1A_2$ in $A^2$ can scatter. For each pair of initially occupied donors, the two holes and two spectator boson momenta identify the $c$ momenta uniquely. Distinct such records are orthogonal. The $P_{3/4}$ weights there are one. For every accepted $u$, the remaining $v$ has component magnitudes at most $3/4+3/4+1/4=7/4$. Hence $P_{7/4}(v)=1$ and $\sum_u n(u)=V$. Each single-donor sum of squared production strengths is one. For donor counts $n_1,n_2$, $K=4|\lambda|^2 n_1n_2/V$. Independent preparation gives $\mathbb E K=4|\lambda|^2 f^2 V$. Thus in each box

$$
 \boxed{\delta Y=-\frac{|\lambda|^2 f}{45}t^6+O_m(t^8),
 \qquad Z=\frac{|\lambda|^2 f}{9}t^6+O_m(t^8).}
$$

The negative term comes from interference, despite the opening of an additional final channel. Treating scattering only as a way to empty occupied states misses this early effect.

## 3. A uniform interval and a limit at fixed density

For $f=1/4$, $\lambda=1$ the bounds below show that $\delta Y<-0.0014t^6$ and $Z>0.0237t^6$ for all allowed boxes and in their limit on the following short intervals.

| Model | Positive time through | Absolute error after division by $t^6$ |
|---|---:|---:|
| B | $1/2500$ | below 0.004068 |
| F | $1/40000$ | below 0.004068 |

The intervals are deliberately conservative. The much shorter interval in F reflects a weaker estimate. The [rational checks](redistribution.py) use two extensions of [the main proof](window.md).

### Connected graphs through 120 vertices

Use $2i,2j$ cubic vertices of the two copies and $2l$ scattering vertices, $k=i+j$ and $n=k+l$. For the difference, terms without scattering cancel. For $Z$ they vanish. A nonzero term requires $i,j,l\ge1$ since the first scattering acting on the initial population needs both daughter families. Equivalently, following the vacuum $c_h$ and $d_2$ contractions for either copy without any cubic vertices would impose a cyclic strict order. Each vertex type occurs equally often in the forward and reverse directions by pairing the bosons and the $d$ species.

The same disconnected cancellation as in [window.md](window.md) holds because each vertex has even fermion parity. Now there are $3k+4l$ lines and $2n$ vertices. A tree leaves $k+2l+1$ independent momentum sums, matching the powers of $1/V$ in the vertices and density. Every fixed order has a limit by the same piecewise continuous sum argument.

There are $(2n)!/(i!j!l!)^2$ type and orientation words. The two donor, two boson and two $d$ matchings contribute at most $(i!j!l!)^2$ choices. The remaining $c$ matchings contribute at most $(i+l)!(j+l)!$. The root commutator has multiplicity at most two and the other insertion sides give $2^{2n-1}$. Time ordering divides by $(2n)!$. We bound each normalized graph by $G_{k,l}$ below. Thus the absolute coefficient for either observable is bounded by

$$
 4^n\sum_{i+j+l=n,\ i,j,l\ge1}(i+l)!(j+l)!\,G_{i+j,l}.
$$

**B.** Remove the narrow $b_1,b_2,d_1$ lines. Let the remaining graph have $h$ components. For either copy separately, keep its cubic vertices, all scattering vertices and just the lines of its donor, its $c$ species and $d_2$. This is a union of cycles. Each cycle needs a donor occupation contraction $f_q$, since otherwise the vacuum and donor hole contractions force a strict word ordering around the entire cycle. A component containing scattering contains cycles of both copies. Thus there are at least $h+1$ occupied donor lines and $h\le k-1$.

Omit one such line per component and an additional one on the other copy's cycle in one scattering component. This preserves connectivity in each component because the alternate paths around the cycles avoid all omitted donor lines. Keep every $d_2$ edge (a matching), extend to a spanning forest, then join the components by $h-1$ narrow lines. The latter cost at most 64 each. The free non-narrow lines consist of the $h+1$ chosen donor lines of mass $f$ and $l-1$ other lines each of mass at most $729/64$. The free narrow sums are one. After division by $2f$ this gives

$$
 G_{k,l}^{B}=\tfrac18\,16^{k-2}(729/64)^{l-1}.
$$

**F.** The cubic donor and boson lines form $h\le k$ cycles, each with an occupied donor line. Remove one such line per cycle. The scattering vertices are initially joined in $l$ pairs by $d_2$. Among the $c_1$ or $c_2$ lines joining two scattering vertices, keep all of the more numerous species first. Together with $d_2$ they form a forest, since a cycle would require a strict order around vacuum lines. Extend to a spanning tree.

There are $h+l-1$ joining edges beyond the cubic paths and $d_2$ matching. Charge at most 64 for each. Each retained scattering-to-scattering $c$ line costs only one, saving a factor 64 that covers a free such line of mass at most $729/64$ from the other species. Two distinct joining edges must connect a cubic vertex to a scattering vertex, one for each copy. Each such line has mixed weight $\sqrt{nP_{3/4}}$ of peak 8, saving a further factor 64 together. Free mixed sums are at most one by Cauchy–Schwarz on the narrow support. The remaining free narrow sums are one and the $h$ omitted donors give $f^h$. Consequently

$$
 G_{k,l}^{F}=\tfrac12\,16^{k-1}64^{l-1}.
$$

### Absolute convergence at high orders

Pair only the bosons as in [window.md](window.md). Each scattering insertion always sums to a commutator. It replaces one chosen fermion by three, attaching one anticommutator kernel, with at most one orientation per field. Cubic openings replace one fermion by one and cubic closings insert two. After $q\ge1$ vertices there are $p$ fermion fields and $u$ unclosed bosons with $p+u\le2q+2$, by induction.

Divide fermion fields by the square roots of the following coincident upper bounds. They need not be optimal. Use $B_a=27/8$, $B_c=729/64$ for either smearing of $c$, $B_{d_2}=(21/4)^3$, and $B_{d_1}=243$ in B or $27/8$ in F. A matched cubic pair costs $B_aB_c J_b$ before normalized fermion contractions. Split its cost equally between opening and closing. The square root is below 50 in B and 11 in F. A scattering vertex costs $B_c\sqrt{B_{d_1}B_{d_2}}$, below 2140 and 252 respectively.

Use the [trapezoid kernel bound](radius.md) of 3 and narrow bound of 64. In F a mixed $c$ contraction has a one-dimensional multiplier $\sqrt n$. Its transform is bounded by $2/3$ and by $16/(2\pi |x|)^{3/2}$. For the latter integrate once by parts. On each half the derivative has magnitude $2v^{-1/2}$ in the distance $v$ from the outer endpoint. After rescaling, partial integrals of $u^{-1/2}e^{iu}$ from zero have magnitude at most four by splitting at one and integrating by parts on the rest. Integrating the transform bounds on either side of $|x|=1$ gives a norm below six, hence below 216 in three dimensions.

In B the normalized contraction for a cubic opening costs at most one. For scattering it costs at most $64/243$, giving combined cost below 564 for a scattering and its edge. Each action after the root costs at most $(50+564)p+50u\le1228(q+1)$. In F each normalized fermion edge costs below 19, hence the analogous bound is $(11+252)19p+11u\le10000(q+1)$. At the root allow four times the larger vertex cost, covering both copies for the count $N$ or two orientations and the factor two for $D$.

With $(M,L)=(2140,1228)$ in B or $(252,10000)$ in F, integration of the tree and time ordering therefore bound the coefficient of order $2n$ by $8M L^{2n-1}$ per mean initial donor. The difference uses the same tree expansion restricted to words with scattering. No power of $V$ remains. At the endpoints $T$ above, summing the connected bound for $n=4,\ldots,60$ after division by $T^6$ gives less than 0.004067. The remaining contribution is at most
$$
 \frac{8M}{L}\frac{(LT)^{122}}{(1-(LT)^2)T^6}<10^{-15}.
$$
This proves the table and permits taking the large-volume limit inside the series. The widely separated time guarantees have no interpretation as physical scattering times.

## 4. A finite counterexample to extrapolation

The [direct evolution](scatter.py) uses one spatial axis, $V=m$, unit scattering strength and the same momentum profiles in that axis. It checks every one of 256 initial occupation patterns per model at $m=4$, including the exact coefficients $-1/180$ and $1/36$ per mean initial donor at quarter filling. It also checks the return amplitude by taking the inner product of $A^2\psi$ with $S^2A^2\psi$.

At $m=8$ put **one donor per copy** at $q_1=-1/2$, $q_2=3/8$. Let $X(t)$ be the raw change in the mean pair count compared with scattering switched off. The count without scattering is $2\sin^2 t$. Here $K=4/V=1/2$, so the leading raw change is $-t^6/180$. The script checks charges and momentum on 327 visited basis states in B and 6,098 in F. All three allowed $d_1$ momenta participate. Counting only states within the narrow production band in F would omit allowed inverse processes.

| Model | $X(1)$ | $X(2)$ | Mean $D$ at 2 | Interval containing a crossing of $X$ |
|---|---:|---:|---:|---|
| B | −0.00236601 | +0.02616196 | 0.11524209 | $(1.6827565437,1.6827565438)$ |
| F | −0.00230464 | +0.04500897 | 0.09391477 | $(1.5868262006,1.5868262007)$ |

### Arithmetic checks

The calculation represents amplitudes as $x_s\sqrt{W_s/W_{\rm input}}$ in the normalized occupation basis. For $W_s$ multiply the weights for occupied fermion modes and the boson weight to its occupation power times the occupation factorial. Use the donor profile for $a$, the wide profile for $c$ in both models, and the specified scattering weights for $d$. For bosons use the production profile divided by $m$. In F additionally multiply donor and boson single-mode weights by two on odd integer labels. On these small grids the narrow fermion factors then combine with the two parity factors to give rational transformed links because $p=q-k$. The code checks that every link becomes integral after multiplication by 2016. It uses the original weights for the physical norm and implements the adjoint conversion and scattering.

For each of the two evolutions, the wave series through degree 39 has norm error at most $|t|^{40}\|H^{40}\psi\|/40!$ by the integral remainder and unitarity. At each reported endpoint the script verifies this is below $10^{-16}$ in the physical norm. Each count operator has norm at most two in this sector, so the combined error for $X$ is below $10^{-15}$. The endpoint signs in the table clear that allowance using integer and rational arithmetic. The decimal means are rounded.

### Why there is only one crossing through time 2

Let $P(t)$ be the raw difference computed from the two degree-39 waves and $E=X-P$. Write $x=t/2$ and $\epsilon=10^{-16}$. The norm error is bounded by $\epsilon x^{40}$ on $[0,2]$ and the error in the wave derivative by $20\epsilon x^{39}$, by the same integral remainder applied to the derivative. The exact wave has derivative of norm $\|H\psi\|=\sqrt2$. Each polynomial wave has norm below two. The product rule with the count norm at most two then gives $|E|\le10\epsilon x^{40}$ and $|E'|\le400\epsilon x^{39}$.

Set $z=t^2$. The error in the derivative of the normalized difference is bounded by
$$
 \left|\frac{d}{dz}\frac{E}{t^6}\right|
 =\left|\frac{E'}{2t^7}-\frac{3E}{t^8}\right|<2\epsilon .
$$
The lower Taylor coefficients cancel, so $P(t)/t^6$ is a polynomial in $z$ of degree at most 36. Write its $z$ derivative evaluated at $z=4u$ in the degree-35 Bernstein basis on $[0,1]$. For $u^j$ the coefficient at position $i$ is $\binom{i}{j}/\binom{35}{j}$ for $i\ge j$ and zero otherwise. The basis functions are nonnegative and sum to one. The smallest coefficient exceeds 0.00016 in each model. Thus $X(t)/t^6$ is strictly increasing on $0<t\le2$. Each bracket contains the first positive zero, unique on this interval.

The positive late changes apply to this particular finite coherent system. They do not determine the sign at late times in a macroscopic plasma. A realistic cascade would include many species, varying energies, angular distributions and expansion. For an example of a kinetic treatment with redshift and in-medium splitting see [Mukaida and Yamada](https://arxiv.org/abs/2402.14054). Here the resonance and scattering profile are imposed. The calculation predicts no temperature or cosmic heating rate.
