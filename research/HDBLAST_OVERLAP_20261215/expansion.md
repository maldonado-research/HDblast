# How much expansion does partial resolution allow us to rule out?

[Study guide](README.md) · [Exact tests](limits.py) · [Independent audit](audit.py) · [45 results](limits.csv) · [Original mixing bound](../HDBLAST_MIXING_BOUND_20261215/README.md)

**Distinguishable final states need not imply rapid visible heating.** This study gives two separate routes to a population bound. In one, the instantaneous interaction of a chiral field has only three independent flavour directions. In the other, the local collision matrix may have full rank. Its effect on previously protected combinations is limited by the duration over which it resolves their different frequencies.

### How to read the numbers

Let $A$ be the scale factor relative to the initially empty gas at $a=1$. Each entry rules out 99% visibility at every $1\le a\le A$ under the specified model. It gives no upper bound on the time needed. The mass spread is the full width of the grid divided by the reference mass. For a centered rectangular window the cap $B$ bounds $G T$ throughout the history, with $G$ the **sum** of the lab rates in one flavour block and $T$ the window duration. All quantities inside this product use matching time units. Zero is the coherent case. A larger cap allows a wider class of responses.

| Spread | $B=0$ | $B=0.1$ | $B=1$ | $B=4$ | $B=16$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-1}$ | 16 | 16 | 15 | 14 | 10 |
| $10^{-2}$ | 26 | 26 | 25 | 23 | 19 |
| $10^{-3}$ | 41 | 41 | 40 | 37 | 31 |
| $10^{-4}$ | 123 | 123 | 117 | 103 | 79 |
| $10^{-5}$ | 247 | 245 | 234 | 207 | 161 |
| $10^{-6}$ | 486 | 483 | 460 | 409 | 319 |
| $10^{-8}$ | 4,385 | 4,328 | 3,883 | 2,963 | 1,684 |
| $10^{-10}$ | 94,487 | 93,248 | 83,673 | 63,854 | 36,297 |
| $10^{-12}$ | 2,035,678 | 2,008,980 | 1,802,692 | 1,375,711 | 782,005 |

Even the $B=1$ column preserves the [earlier nine integer exclusions](../HDBLAST_MIXING_BOUND_20261215/limits.csv). The proof is stronger because it now uses the energy cost of filling the surviving fermion states and the feedback of those particles on the expansion. An improved lower bound does not establish a change in the actual heating time. The larger caps stress-test the local prescription. Averaging over many collective lifetimes may have no physical justification.

## 1. Shared assumptions

Take a regular solution of the [signed sweep model](../HDBLAST_MIXING_BOUND_20261215/README.md). We restate the essential assumptions because they matter for applying the bounds.

* Set $n=\log a$, $H=gmq$, $q_i=20$, $g=5.1\times10^{-7}$, $\mu=0.01$, $\kappa=\sqrt{1-4\mu^2}$, $1.477<\beta<1.478$. Here $m$ is the oscillating field mass and the normalization density is $\rho_0=3M_{\rm Pl}^2(gm)^2$. The [starting row](../HDBLAST_SEQUENCE_20261215/late.csv) is identified in the code. Energies and lab rates below are divided by $m$, and times are multiplied by $m$.
* The initially empty heavy and visible sectors have comoving energies $D,V$ in units $a^4\rho/\rho_0$. There is constant hidden radiation $W$, and $J=a^3\rho_\phi/\rho_0$ is the pressureless field with $399<J_i=400-W<400$. Put $Y=aJ+D+V$. Assume nonnegative components, common free kinetic mass $\mu m$ for heavy stress, radiation pressure for visible and hidden matter, and conservation of the combined stress. Then $q=\sqrt{Y+W}/a^2$, $J\le dY/da\le Y/a$, $Y\le aJ_i$, and $20/a^2\le q\le20/a^{3/2}$. The target is $V/Y\ge0.99$. Hidden radiation is excluded from this denominator.
* There are $N=160$ Dirac flavours in blocks of sizes $54,53,53$, with the same number measure per spin and charge. On the shell labelled by $y$, $p=\kappa y/(2a)$, $\epsilon=\sqrt{(\kappa y/2)^2+(a\mu)^2}$ and $dC=2\kappa^3y^2\,dy/(N\beta)$. The heavy comoving energy is $D=\int\epsilon\,\mathrm{tr}F\,dC$. Traces are averaged over spin and charge as appropriate. Each matrix satisfies $0\preceq F\preceq I$.
* At $a=y$ the field produces particles in a single jump. With pre-jump mean occupation $f_{\rm in}=\mathrm{tr}F^-/N$, use $s=1-\exp[-\beta J/(\kappa^2a^3q)]$, $J'=-\kappa^3a^3s(1-2f_{\rm in})/\beta$ and $F^+=(1-2s)F^-+sI$. The [paired version](vertex.md) is allowed if the same trace and projected jump inequalities hold. Incoming occupation may be nonzero. Incoming pair coherence is excluded at the jump in this table. See [the separate calculation with arbitrary phases](pairs.md). There are no other sources for $J$.
* The split masses enter the phase Hamiltonian $h=\mathrm{diag}\,h_j$ with $h_j=\sqrt{p^2+\mu^2 r_j^2}$ and $r_j=1+\Delta[j/(b-1)-1/2]$, $0\le j<b$ in each block. Production and stress keep a common mass. This is an additional modelling assumption. A proof for a renormalized stress tensor with species-dependent energies and interaction energy is still needed.

Let $P$ denote the three instantaneous reference directions, $Q=I-P$, $f=157/160$, and $d=\mathrm{tr}(QF)$. We use the word dark only for the combinations orthogonal to these directions. The hidden radiation is a separate component. In a partially resolved model the dark combinations can interact.

## 2. Two alternative microscopic assumptions

**Instantaneous vertex.** Use [the chiral spinor model](vertex.md). At a given momentum and helicity, the interaction annihilates or creates only the specified combinations, even if the visible products subsequently scatter. The projected count commutes with this interaction. The free redshift-induced particle–antiparticle term can be included with the [corrected observable](connection.md) between jumps. This case uses the column $B=0$. Orthogonality of complete outgoing states does not invalidate the commutator argument. See [the emission calculation](unitarity.md).

**Local rate model.** Alternatively start from
$$
 F'=\frac{-i[h,F]+A_g-\{\Gamma,F\}/2}{gq},\qquad
 0\preceq A_g\preceq\Gamma,\qquad
 \Gamma=G\,\mathbb E[\,w(t)w(t)^\dagger\,],\quad
 w(t)=e^{iht}v .
$$
These equations apply within each block. Here $A_g$ is a gain matrix, allowing inverse reactions. The evolution preserves the two Pauli inequalities by variation of constants for $F$ and $I-F$. The normalized vector $v$ has components proportional to $r_j/\sqrt{h_j}$, as for [time-dilated widths](../HDBLAST_MIXING_BOUND_20261215/rotation.md). A nonnegative scalar factor such as a common statistical enhancement can be included in $G=\mathrm{tr}\Gamma$. The window law, $G$ and gain can change with the state, momentum and expansion. Require $4G\mathbb E|t|\le B$ at every relevant point. A centered uniform window of length $T$ gives $\Gamma_{jk}=Gv_jv_k^*\,\mathrm{sinc}[(h_j-h_k)T/2]$, with $\mathrm{sinc}(x)=\sin(x)/x$. For distinct energies and $T>0$ this matrix has full rank when $G>0$, by independence of exponentials on any open interval.

This local equation uses frozen energies inside the window. It is a hypothesis about the generator. It should not be appended to a microscopic calculation already resolving the same phases. Nor does positivity guarantee thermodynamic consistency. The [single-shell example](shell.md) specifies its bath explicitly. The expansion theorem assumes that a common stress and the stated gain and loss model admit a solution.

### How much population can a finite window move?

In one block let $Q_b=I-vv^\dagger$ and $\sigma_b=\|Q_b h v\|$. For a single unit vector $w$ put $z=\|Q_b w\|$. The only possible nonzero eigenvalues of $\{Q_b,ww^\dagger\}/2$ are $(z^2\pm z)/2$. Hence the maximum absolute contribution to the projected trace of the collision term is bounded by
$$
 G\,\mathbb E\left[\frac{z+z^2}{2}\right].
$$
Indeed the loss alone is bounded above by the positive eigenvalue and below by the negative one before averaging. The projected gain ranges from zero to $G\mathbb E z^2$. The two endpoints correspond to the same bound by exchanging occupied and empty states. This argument needs no decomposition of the gain into windows.

On the phase trajectory, $\arcsin z=\arccos|v^\dagger w(t)|\le\sigma_b |t|$. To see this, remove the mean phase. The velocity is orthogonal to $w$ with norm $\sigma_b$, so $u=|v^\dagger w|$ satisfies $|du/dt|\le\sigma_b\sqrt{1-|v^\dagger w|^2}$ wherever differentiable. Integrate from zero, extending across endpoints by continuity. The elementary inequality $(z+z^2)/2\le(4/5)\arcsin z$ follows from the positive Taylor series. After division by $z>0$, the polynomial
$$
 \frac85(1+z^2/6+3z^4/40+5z^6/112)-1-z
$$
is convex and its tangent at $0.85$ is positive at both endpoints. Therefore
$$
 \left|\mathrm{tr}\,Q_b(A_g-\{\Gamma,F\}/2)\right|\le\frac{B}{5}\sigma_b .
$$
The coherent commutator contributes at most $\sigma_b$ per block before division by $gq$, since any two orthogonal unit directions have $2|F_{12}|\le1$. Put $k=1+B/5$. The total transfer rate to bound, apart from projector motion and the separate endpoint allowance below, is at most $k\sum_b\sigma_b/(gq)$. The [exact sign-dependent bound](leakage.md) is useful for short centered windows. The linear bound here avoids a limit in which the duration is fixed as the masses approach one another.

## 3. Uniform dispersion and rotation bounds

Write $R=(2+\Delta)/(2-\Delta)$. In the original weights $r_j/b$ the variances of $r_j,r_j^2$ are bounded by $m_2\Delta^2,4m_2\Delta^2$ respectively, with $m_2=(b+1)/[12(b-1)]$ by the [grid identities](../HDBLAST_MIXING_BOUND_20261215/README.md). Both alternative directions have normalized weights at most $R$ times these weights. For the local rate model this follows by monotonicity of $r/h$ and its ratio bound. For chiral weights $1\pm p/h$ see [the spinor analysis](vertex.md). Evaluating the new variance around the old mean proves the variance comparison. The Lipschitz constants in $r$ and $r^2$ then give
$$
 \sigma_b\le\rho\Delta\min(\mu/2,\mu^2a/(\kappa y)),
 \quad \rho=0.62\ \text{for}\ \Delta\le0.1,\quad
 \rho=0.59\ \text{for}\ \Delta\le10^{-4}.
$$
Indeed $(54/156)R<\rho^2$ in each range. All bounds here use $0\le\Delta\le0.1$.

The integrated change from rotating the three projectors is at most $9\log R/4$ per free segment in either case. For the local direction the [earlier proof](../HDBLAST_MIXING_BOUND_20261215/rotation.md) even gives $3\log R/4$. For the chiral interaction the extra [particle–hole correction](connection.md) is less than $0.006+6(R-1)[0.786+(R-1)/4]$. We use a common conservative bound
$$
 c=0.02+8.25(R-1)
$$
for both effects combined. This allowance is for the **net change between endpoints** on a given shell, once before the jump for refilling and once after the jump up to the requested readout. The two models are alternatives. In particular, the microscopic commutation argument for the correction is not assumed for an arbitrary gain matrix.

## 4. How many surviving particles could fit?

The trace jump integrated with the number measure is $-2\,dJ$. The projected count just after crossing satisfies $d^+\ge f\,\mathrm{tr}(F^+-F^-)$ by the [signed jump inequality](../HDBLAST_MIXING_BOUND_20261215/README.md). A negative net source poses no problem. Integrate over the specific shells being tracked and subtract the bounds on subsequent losses.

If $V/Y\ge0.99$ at $a$, then $aJ+D\le0.01 Y<4a$, so $J<4$. Suppose the tracked count has a positive lower bound $U$. Its occupancy per shell is at most $fN$ by Pauli exclusion. Among arrangements with this count, the minimum total comoving momentum magnitude is obtained by filling the ball from $y=0$ with $fN$ states, even if some of those modes are unavailable. Subtract this ball from the actual profile. The difference changes sign at the ball radius and has zero integral for equal counts. Weighting the difference by momentum minus the radius in momentum units gives a nonnegative integral. The ball gives
$$
 U=\frac{2f\kappa^3 y_F^3}{3\beta},\qquad
 P_{\min}=\frac{3\kappa y_F}{8}U
 =\frac38\left(\frac{3\beta}{2f}\right)^{1/3}U^{4/3}.
$$
Apply the triangle inequality to the two-component vectors $(a\mu,\kappa y/2)$ integrated against the nonnegative count. For a larger actual count both lower bounds increase. Thus **visibility is impossible** if
$$
 (\mu A U)^2+\left(\frac38\right)^2
 \left(\frac{3\cdot1.477}{2f}\right)^{2/3} U^{8/3}\ge(4A)^2.
$$
Here $A$ is the end of a tested interval. For fixed positive $U$ the test after division by $A^2$ only becomes stronger at earlier times. The script checks the sign before cubing, so all decisions are rational.

## 5. Track all shells up to a possible crossing

First improve the expansion estimate without guessing when the field decays. Even for maximal net production, $J(a)\ge J_i-(a^3-1)/(3\beta)$. Integrating $dY/da\ge J$ gives
$$
 Y(10)\ge10J_i-\frac{(10^4-1)/4-9}{3\beta}>58^2.
$$
Thereafter $q\ge58/a^2$. For a primitive $L$ define $\mathcal R_L(A)=L(A)$ through 10 and $\mathcal R_L(A)=L(10)+(20/58)[L(A)-L(10)]$ thereafter.

Track $1\le y\le z$ from each production jump up to the readout. Write $x=\min(z,A)$ and
$$
 G_z(A)=3x^5-5x^3+2+5(x^2-1)(A^3-x^3).
$$
This is the integral from 1 to $A$ of $15a^2[\min(a,z)^2-1]\,da$. The momentum estimate from §3 bounds the loss rate per shell by $3k\rho\mu^2\Delta a/(gq\kappa y)$ in addition to the endpoint allowance. Integrate with $dC\,d\log a$ over $1\le y\le\min(a,z)$ and use the improved expansion estimate. The resulting loss is at most
$$
 k\frac{\rho\kappa^2\mu^2}{5N\beta g q_i}\Delta\,\mathcal R_{G_z}(A)+c\,V_x,
 \qquad V_x=\frac{2(x^3-1)}{3N\cdot1.477}.
$$
Here $V_x$ denotes a shell volume, separate from the visible energy $V$. The coefficient after $k$ is below $0.00515$ for the wide grids and $0.0049$ for the narrow grids.

At any candidate crossing at or before $A$, the all-shell jump sum contributes more than $2f(399-4)>775$. Use
$$
 U=775-0.00515\,k\Delta\mathcal R_{G_\infty}(A)-c\,V_A
$$
in §4. This lower bound assumes the target has been reached. It suffices through 16 for every $\Delta\le10^{-4}$ and $B\le16$.

## 6. Follow only the earlier particles

For $\Delta\le10^{-4}$ and $B\le16$, consider the shells that have crossed by 16. Before crossing, the original dark occupation is zero and the three bright directions can hold at most three particles in the normalized trace. Integrate the same transfer rate up to $a=y\le16$, using $q\ge q_i/a^2$ and $(y^3-1)/y\le256$. This gives
$$
 f_{\rm in}\le\frac{3+c+k\rho\mu^2\Delta\,256/(\kappa g q_i)}{N}<0.025 .
$$

To bound the remaining field, put $t=a^{3/2}$ and $z=\beta J/(\kappa^2q_i t)$. The exponent in the survival probability has magnitude at least $z$ by the upper bound on $q$. For $p(z)=\sum_{i=1}^6 z^{i-1}/i!$, positivity of the exponential series gives $s\ge zp/(1+zp)$. Consequently
$$
 -\frac{d\log J}{dt}\ge\frac{2\kappa\cdot0.95}{3q_i}\frac{p(z)}{1+zp(z)} .
$$
The ratio decreases with $z$ because $p'-p^2\le0$ coefficient by coefficient. Start at 400 and use 1,008 steps of length $1/16$ to $t=64$. In each interval evaluate the rate lower bound at the left endpoint with the current upper bound on $J$, $\beta=1.478$ in $z$, and $0.99979$ for the prefactor's $\kappa$. The field decreases so this bounds the rate throughout. Divide the upper bound by one plus step length times rate, rounding the result upward to a multiple of $10^{-6}$. This uses $e^x\ge1+x$. The result is $J(16)\le104.873886<105$. The [independent audit](audit.py) changes polynomial order, mesh and rounding.

At $A\ge16$, the early jump sum less the entire endpoint cost exceeds $2f(399-105)-c\,V_{16}>576$. Two valid choices in §4 are therefore
$$
 U=576-0.0049\,k\Delta\mathcal R_{G_{16}}(A),\qquad
 U=576-5013\,k\Delta\mathcal R_L(A),\quad L(a)=a^2-1.
$$
For the second use the mass estimate from §3 on at most the full early volume. The loss rate per unit $\log a$ is bounded by $k\Delta\,3\rho\mu V_{16}/(2gq)<200520\,k\Delta/q$. Integrating with the same two lower bounds on $q$ gives the stated coefficient.

## 7. The survivors also sustain expansion

The preceding mass estimate has a second use. Define a comparison function
$$
 Z(a)=576-200520\,k\Delta\int_1^a \frac{d\log x}{q(x)} .
$$
After 16 the actual early projected count is at least $Z$. Wherever $Z>0$, $D\ge a\mu Z$ implies $q\ge\sqrt{\mu Z}\,a^{-3/2}$ there. Through 16 this last inequality already follows from $q\ge20/a^2$ and $Z\le576$. There is no differentiation of a net endpoint error.

Until first contact with 400, integrate the resulting differential inequality to obtain
$$
 Z^{3/2}\ge24^3-2005200\, k\Delta (a^{3/2}-1).
$$
Since $24^3-20^3=5824$, a sufficient condition to stay strictly above 400 through $A$ is
$$
 (2005200\,k\Delta)^2 A^3\le5824^2 .
$$
For $a\ge16$ that alone contradicts $D<4a$ at a crossing. Section 5 covers earlier times. This is the origin of the $(k\Delta)^{-2/3}$ dependence in the last three rows. The argument applies to regular solutions lasting that long under all the assumptions of §1.

The code searches each monotone range and checks both the reported integer and its successor. Failure at the successor means that these sufficient inequalities have run out. There is no prediction of an onset at that value.
