# Opposite signs over a common time interval

[Overview](README.md) · [Exact checks](certify.py) · [Massive particles](dispersion.md) · [Expansion](expansion.md)

A short-time expansion in any fixed box can be misleading. If the error grows with the number of particles, its useful interval might shrink to zero as the box grows. Here we control that error by counting the same quantum processes two ways. One count is efficient at low orders. The other proves convergence independently of the box size.

## Result

In the two models below let $Y_m$ be the expected number of daughter pairs divided by the expected initial donor number. For $m=4,8,12,\ldots$, filling $f=1/4$ and flat resonant energies, put $T=1/50$. For every $0<|t|\le T$,

$$
 \boxed{\quad Y_{m,B}(t)>t^2+0.84t^4,\qquad
 Y_{m,F}(t)<t^2-1.51t^4.\quad}
$$

The same inequalities hold in the limit $m\to\infty$ along these grids. The two models give **identical isolated donor dynamics**. Model B makes the boson states easier to share. Model F concentrates the daughter fermions instead. At $t=0.02$ the guaranteed separation is more than $3.76\,10^{-7}$ pairs per initial donor. The leading count is $0.0004$. The effect is small at the time we can guarantee it.

Here time is dimensionless, with the angular frequency unit chosen so that each initially available donor has total squared coupling one. The estimate is sufficient. It places no upper limit on how long a sign persists. The calculations use prescribed couplings, a supplied source and initially empty daughter modes.

## Hamiltonian and preparation

Use a three-dimensional periodic spatial box of side $m$, volume $V=m^3$ and momenta $j/m$ in cycles per unit length, $j\in\mathbb Z^3$. The physical wave vector is $2\pi j/m$. Momentum addition has no wraparound. The interaction is

$$
 H_I=A+A^\dagger,\qquad
 A=\sum_{q=k+p}\sqrt{a(q)b(k)c(p)/V}\ c_p^\dagger b_k^\dagger a_q .
$$

The letters with subscripts are canonical mode operators. The functions are nonnegative **squared** multipliers. Donors $a$ and daughters $c$ are different fermionic species. The other daughter $b$ is bosonic. A diagonal free Hamiltonian with constant $E_a=E_b+E_c$ commutes with this interaction. We work in the interaction picture. Charge conservation fixes $N_a+N_c$ and $N_a+N_b$, so $N_c=N_b$ on the evolving input. Inverse conversion, including into initially empty donor modes, is part of the dynamics.

Take products over the three axes of the following one-dimensional functions. Write $(u)_+=\max(u,0)$.

$$
 L_R(x)=(1-|x|/R)_+,\qquad P_R(x)=2L_{2R}(x)-L_R(x),
 \qquad n(x)=4L_{1/4}(x).
$$

| Model | Donor $a$ | Boson $b$ | Fermion $c$ |
|---|---|---|---|
| B | $P_{1/2}$ | $n$ | $P_{3/4}$ |
| F | $P_{1/2}$ | $P_{3/4}$ | $n$ |

The donor input has independent diagonal Bernoulli occupations with probability $f$ on $[-1/2,1/2)^3$, zero elsewhere. Both daughters start in vacuum. The donor and wide multipliers are exactly one for every initially accessible decay. The normalized sum of the narrow profile is one. For a single donor there is just one coupled combination of outgoing states of unit strength, giving $\sin^2 t$ in either model. The new taper differs from the sharp cubes in the [earlier calculation](../HDBLAST_DELAY_20261215/density.md). The theorem does not extend to sharp interaction edges by simply taking a limit.

## The coefficient and its margin

Write $w_{qk}=a(q)b(k)c(q-k)/V$, $\Gamma_q=\sum_k w_{qk}$, $U_k=\sum_q f_qw_{qk}$, $W_p=\sum_q f_q w_{q,q-p}$. Here $f_q$ denotes the input donor mean. For the unnormalized count the second and fourth coefficients are

$$
 G=\sum_q f_q\Gamma_q,\qquad
 \frac{\sum_k U_k^2-\sum_p W_p^2-\sum_q f_q\Gamma_q^2}{3}.
$$

For a quick derivation, fix an occupied donor set $D$ and let $\gamma=\sum_{q\in D}\Gamma_q$. One inverse from the one-pair state restores the donor by momentum conservation. Expansion of the one- and two-pair probabilities gives the fourth coefficient $-\gamma^2/3+\|A^2|D\rangle\|^2/6$. For two distinct donors the two orders add. Interchanging the final partners cannot preserve both donor momenta unless the bosons coincide or the fermions coincide. Equal bosons double the squared weight and equal fermions forbid it. Thus the norm squared is four times the sum over unordered donors $q,r$ and their channels $k,l$ of $w_{qk}w_{rl}(1+\delta_{kl}-\delta_{q-k,r-l})$. Averaging cancels the disconnected terms and gives the expression above. The [previous derivation](../HDBLAST_DELAY_20261215/density.md) includes detuning.

Here $G=fV$. Set $r=m/4$ and take two independent integers $i,j$ with probability $(r-|i|)_+/r^2$. Per axis the narrow sum of squares after normalization is $m\sum_i\Pr(i)^2$. The wide one is the expected overlap fraction of two shifted donor intervals, $1-\mathbb E|i-j|/m$. For $C_h=h(h+1)/(2r^2)$ the mean distance divided by $m$ is $(4/m)\sum_{h=1}^{r-1} C_h(1-C_h)$, by counting crossings of each gap. Multiplication over axes yields

$$
 D_m=\left(\frac83+\frac{64}{3m^2}\right)^3
 -\left(\frac{53}{60}+\frac{4}{3m^2}+\frac{128}{15m^4}\right)^3,\qquad
 Y_{m,B/F}(t)=t^2+\frac{\pm fD_m-1}{3}t^4+R_m(t).
$$

The plus sign is B. On $0\le u=1/m^2\le1/16$ the first cube has derivative at least $64(8/3)^2$ and the second at most $3(4/3+16/15)$. Thus $D_m\ge D_\infty=3947123/216000$. At $f=1/4$ the B coefficient is at least $3083123/2592000$ and the F coefficient at most $-4811123/2592000$. The change of sign of the B coefficient occurs at $f=1/D_m$. Our time guarantee below is for quarter filling.

## Two bounds for the same expansion

Let $Y^{[2s]}$ denote the entire term with $2s$ interaction insertions, including its time integrals. Each finite box has finitely many coupled modes and each occupied input evolves in a finite-dimensional charge sector. This justifies its Dyson expansion without modifying the canonical boson relations. Expand $N_c$ in nested commutators. The first, innermost action replaces $N_c$ by the two signed cubic vertices. Further actions insert a vertex on the left or right with opposite signs. Number vertices from inside out, latest time first. Odd terms vanish by boson vacuum. We give bounds before the integral over ordered times, whose volume is $|t|^{2s}/(2s)!$.

### A. Connected momentum sums

Expand all left and right choices. Wick's rule applies to the input product of fermion occupation mixtures and boson vacuum. Every vertex creates both daughters or annihilates both, with the opposite donor action. A complete pairing joins vertices by three perfect matchings, one per species.

Only connected diagrams need be kept. For a disconnected pairing select the smallest vertex index in a component disjoint from vertex 1, using the smallest such index over all those components. Flip that vertex's insertion side. The vertex crosses only earlier indices, none paired to it. Its order relative to all its partners is unchanged. Moving its two fermion fields past whole vertices gives no fermionic sign, while the commutator sign reverses. This is a cancelling involution at the same assigned times and momenta.

For a connected graph each of the $3s$ edges carries a momentum. A vertex supplies the conservation equation. Orient the edges by particle flow so the equations are ordinary signed incidence equations. Any spanning tree fixes its $2s-1$ momenta uniquely in terms of $s+1$ free momenta by successive leaf elimination. The $V^{-s}$ from the vertices and $1/V$ from the density supply precisely one normalized sum per free momentum.

Fix the wide daughter's pairing. Its union with the donor pairing consists of $d$ alternating cycles, including possible double edges. **Every cycle contains a donor occupation factor $f_q$.** In the operator word read left to right, each wide vacuum contraction requires a daughter annihilator before a creator. If all donor lines in a cycle gave $1-f_q$, each donor annihilator would also precede its creator. Following the alternating edges would give a strictly increasing order back to the starting vertex.

Remove one occupied donor line per cycle. Join the resulting $d$ paths by $d-1$ narrow lines, possible by connectedness. The result is a spanning tree. On that tree donor and wide weights are at most one and narrow weights at most $4^3=64$. The free occupied donor lines sum to $f$ each with measure $1/V$ and the remaining narrow lines sum to one each. Dividing by $f$ bounds the normalized sum by $(64f)^{d-1}=16^{d-1}$. Free phases of modulus one respect the same estimate.

For each of $2^{2s-1}$ insertion choices, the allowed left-to-right daughter words have as many annihilation as creation vertices with nonnegative running excess of annihilations. Each closing step from height $h$ has $h^2$ choices of partners for the two daughters. The sum of these products over paths is the secant number $S_{2s}=(2s)![z^{2s}]\sec z$. Indeed an up step from $h$ can be weighted $h+1$ and a down step $h$, since a closed path crosses every height equally often in both directions. The resulting operator on $x^h$ is $(1+x^2)\partial_x+x$. Its exponential acting on 1 is $1/(\cos z-x\sin z)$ by differentiation. Evaluate at $x=0$.

Finally the relative donor permutation with respect to the wide matching has $d$ cycles. Summing $16^{d-1}$ over all permutations gives $(16)_s/16$, where $(16)_s=16\cdot17\cdots(15+s)$. Inserting the next label either starts a cycle or follows an existing label. Including forbidden permutations only enlarges this positive bound. Therefore

$$
 |Y^{[2s]}|\le L_s |t|^{2s},\qquad
 L_s=\frac{2^{2s-1}S_{2s}}{(2s)!}\frac{(16)_s}{16}.
$$

This bound also applies to a sharp profile with the same peak, plateau and normalized sums. It grows too fast to sum to infinite order.

### B. Summing the high orders without a boson cutoff

Use a field for each species, e.g.
$a(x)=V^{-1/2}\sum_q\sqrt{a(q)}\,e^{2\pi i q\cdot x}a_q$.
Then $A=\int c^\dagger(x)b^\dagger(x)a(x)\,d^3x$. For a squared multiplier $i$, let $K_i$ be its kernel $V^{-1}\sum_p i(p)e^{2\pi i p\cdot x}$. Bound its coincident value by $B_i$ and its spatial integral of absolute value by $J_i$.

| Profile | $B_i$ | $J_i$ |
|---|---:|---:|
| Donor | $27/8$ | $\sqrt{27}$ |
| Narrow | $1$ | $64$ |
| Wide | $729/64$ | $\sqrt{27}$ |

The first column comes from trapezoid sums on aligned grids. For the second, the line transform of a tent is a nonnegative squared sinc, with integral equal to the tent peak. The trapezoid $P_R$ is the convolution of centered interval indicators of widths $3R$ and $R$, divided by $R$. Cauchy–Schwarz and Plancherel bound its transform integral by $\sqrt3$. These integrable transforms periodize to the box kernels by matching Fourier coefficients. Periodization cannot increase the integral norm. Multiply across axes.

Pair **only the bosons** by vacuum Wick expansion before summing insertion sides. For a matched pair of indices $i<j$, the relative operator order depends solely on the side chosen at $j$. A left insertion at $j$ requires it to annihilate the boson and $i$ to create it. A right insertion requires the reverse. Hence for each fixed pairing and orientation the side at $i$ is free and sums to a commutator with its fermion bilinear. The later insertion in the expansion, $j$, multiplies on the one allowed side. This regrouping is valid pair by pair, including crossing pairs.

Call $i$ an opening and $j$ a closing. The root opening acts on $N_c$ and gives two possible bilinears, one per orientation. Every subsequent opening acts by the product rule on the existing fermion word. Its commutator with one field uses one canonical anticommutator and replaces that field by the other species, with a sign. Exactly one orientation acts nontrivially on a given field. The orientation fixes the side of its eventual closing. A closing adds two fermion fields and its boson contraction. Thus every vertex after the root attaches by one kernel to an earlier vertex. The $s$ boson edges and $s-1$ fermion edges form a tree.

Normalize the two fermion fields by $\sqrt{B_a},\sqrt{B_c}$ so each has operator norm at most one by the canonical anticommutation relations. Each vertex costs $\sqrt{B_aB_c}$. The root volume integral gives $V$, and successive leaf integrations cost at most $J_b$ or $J=\max(J_a/B_a,J_c/B_c)$, respectively. The remaining fermion expectation is bounded by one. This step needs no estimate on the operator norm of a boson creation field.

The absolute count starts at $x^2$, giving two choices at the root. For $p$ fermion fields and $u$ unclosed pairs an opening has $p$ choices and a closing $u$ choices. The count after $2s$ actions is

$$
 \left.(xy\partial_x+x^2\partial_y)^{2s}x^2\right|_{(1,0)}
 =(2s)!\,[z^{2s}]\sec^2 z .
$$

Indeed $x'=xy,\ y'=x^2$ from $(1,0)$ gives $(\sec z,\tan z)$. The first counts are $2,16,272,7936$. With $C=B_a B_c J_b$ the result is

$$
 |Y^{[2s]}|\le \frac{1}{fJ}\,[z^{2s}]\sec^2 z \ (CJ)^s |t|^{2s}.
$$

For flat energies the resulting series is uniformly convergent on closed subintervals of $|t|<\pi/(2\sqrt{CJ})$. For time-dependent free phases whose kernel norms grow by at most $e^T$ per edge on an interval of duration $T$, allow the extra factor $e^{(2s-1)T}$. Both [dispersion](dispersion.md) and [expansion](expansion.md) satisfy that condition.

### C. Error budget and infinite volume

Both assignments have $CJ<4000$ and $J\ge1$. Nonnegative Taylor coefficients and $\cos(3/2)>1/15$ give $[z^{2s}]\sec^2 z\le225(4/9)^s$. Since $e^{2T}<1.05$, the ratio $4000(4/9)e^{2T}T^2$ is below $3/4$. Use A up to 240 vertices and B thereafter. With $T=0.02$ and division by $|t|^4$, the worst bounds are at $T$.

| Insertions | Absolute error divided by $|t|^4$ |
|---|---:|
| 6 through 240 | $\sum_{s=3}^{120} L_s T^{2s-4}<0.336$ |
| 242 onward | $900 T^{-4}(3/4)^{121}/(1-3/4)<0.000018$ |
| Combined | $<0.34$ |

[certify.py](certify.py) verifies the inequalities with rational arithmetic. This proves the stated margins. A [separate sixth-derivative estimate](local.md) provides a shorter interval by a different method.

For each fixed order use the connected momentum representation. Eliminating tree momenta leaves $s+1$ independent normalized sums over a bounded region. All other momenta are integer linear combinations of them. The products of profiles, occupation factors and phases are Riemann integrable. The finitely many jump surfaces of the input cube pull back to null sets for nonconstant combinations. A constant zero momentum simply takes the fixed input value at zero. Each term therefore has a limit, also after integration over the time simplex by bounded convergence. The uniform summable bound permits passage through the entire series. For flat energies this gives an analytic limit around zero. For the time-dependent examples it gives convergence at fixed physical times within the stated window.

This conclusion concerns one intensive expectation in a specified family of boxes. It does not construct an infinite-volume Hamiltonian or prove equilibration. Neither the number 0.02 nor the signs are universal parameters of the early universe.
