# Can both pairs separate in the same outcome?

Preliminary proof · 15 December 2026 · [One-pair argument](production.md) · [Two-region model](mobile_bounds.md)

**Yes, for this Hamiltonian.** For each finite gap and $J>0$, every normalized right-moving source packet in $I=(4.999,5.001)$ with prepared donors and ground-state environments has strictly positive probability in a transmitted channel with both pairs freely separating and both environments in their ground states. This includes the regime in which no environment wave escapes. The statement concerns a scattering probability integrated over energy. It yields no useful minimum rate.

This proof works for any fixed finite number $N$ of such slabs on the line, with positive lengths $L_j$, disjoint interiors and distinct local coordinates. A pair is represented by one relative coordinate for each labeled donor. There is no exchange of identical particles between donors in this construction. Neither a thermodynamic limit nor a conclusion about an expanding plasma follows.

## Which outcome is tested?

Use the direct sum over donor and daughter states and tensor product over sites described in the two-region model. For any nonempty chosen subset of $m$ donors, require exactly those donors to convert. All other donors remain in $D$. Take outgoing free environment ground states and a smooth real product of nonnegative relative momentum amplitudes $\Phi(\theta)=\prod_j\phi_j(\theta_j)$ over the chosen donors, each normalized in $L^2(0,\pi)$ with compact interior support. Choose

$$
 b(\theta)=\sum_j [2J(1-\cos\theta_j)-\delta],
 \qquad \sup_{\operatorname{supp}\Phi} b<4.999.
$$

For example each selected momentum can be small enough that its summand is negative. Define $p_z$ as in the one-pair calculation, now with all donors in $D$. For transmission take the outgoing row
$$
 q_z^\flat(x,\theta)=
 \frac{\Phi(\theta)e^{-ik_b(z)x}}{\sqrt{2\pi v_b(z)}},
 \qquad k_b(z)=\sqrt{M(z-b(\theta))},\quad v_b=2k_b/M,
 \qquad M=20 .
$$

The velocity is uniformly positive on the real packet interval. The [stationary boundary argument](production.md) applies unchanged. The internal Hamiltonian is still bounded for fixed $N,J$. The interaction has finite spatial support $\mathcal S$. The free packet decays on $\mathcal S$ by integration by parts in total energy, uniformly over the compact momentum product. The varying energy $b$ enters only the outgoing free row. The channel is orthogonal to the incoming one by the donor labels. Thus the scalar scattering element is the nontangential trace almost everywhere of
$$
 -2\pi i F(z)=-2\pi i\,q_z^\flat[V-V(H-z)^{-1}V]p_z .
$$
It remains to prove this function is nontrivial. Direct single conversion no longer suffices when $m>1$.

## Why successive conversions survive

Take $z=r+i$ as $r\to+\infty$ and put $k=\sqrt{Mz}$. On the finite interaction region the free resolvent has operator kernel
$$
 G_0(z;x,y)=\frac{iM}{2K}e^{iK|x-y|},
 \qquad K=\sqrt{M(z-H_{\rm int})}.
$$
Boundedness of $H_{\rm int}$ gives $K=kI+O(|k|^{-1})$ in norm. Since the spatial span is fixed and $\operatorname{Im} k=O(|k|^{-1})$, the restricted kernel is uniformly
$$
 G_0(z;x,y)=\frac{iM}{2k}e^{ik|x-y|}I+O(|k|^{-2}).
$$
Thus the restricted operator norm is $O(|k|^{-1})$ by the finite length of $\mathcal S$. The resolvent identity on this region gives the norm-convergent expansion $\sum_{\ell\ge1}(-1)^{\ell-1}V(G_0 V)^{\ell-1}$ for the transition operator between these external waves, for sufficiently large $r$. Together their normalizations and restricted norms cost $O(|k|^{-1})$.

Free propagation exactly preserves each donor's converted or unconverted sector. Every nonzero matrix element needs at least $m$ flips. With exactly $m$ flips it visits each selected region once. Higher terms sum to $O(|k|^{-m-1})$ in the tested amplitude. Within the first surviving term, replacing all kernels by their leading terms and all external wave numbers by $k$ also costs $O(|k|^{-m-1})$. The latter estimate uses uniform boundedness of $b$ and of the external spatial coordinates.

Let $x_1,\dots,x_m$ be the positions in order of interaction. Their phase is
$$
 \exp\left(ik\left[x_1-x_m+\sum_{\ell<m}|x_{\ell+1}-x_\ell|\right]\right)
 =
 \exp\left(2ik\sum_{x_{\ell+1}<x_\ell}(x_\ell-x_{\ell+1})\right).
$$
Only the left-to-right ordering has constant phase. Every other permutation has a first backward step, whose starting coordinate has a nonzero linear phase coefficient. The ordering is fixed by the assigned intervals apart from a null set, even at contact. Integration over that whole coordinate gives $O(|k|^{-1})$. The unique ordered term integrates to the product of the selected lengths.

Each selected environment contributes $\langle g,Rg\rangle=31/32$. Each daughter is created at its first site, whose sine transform is positive inside the band. Restoring the energy normalization gives
$$
 -2\pi i F(z)=
 \left(\frac{-iM}{2k}\right)^m
 \prod_{j\ {\rm selected}}
 \left[
 L_j\,\frac{31}{32}\int_0^\pi\phi_j(\theta)
 \sqrt{\frac{2}{\pi}}\sin\theta\,d\theta
 \right]+O(|k|^{-m-1}).
$$
The leading coefficient is nonzero. This large-complex-energy calculation tests analytic nontriviality only. It does not approximate the physical probability at energy 5. Boundary uniqueness now gives a nonzero scattering element almost everywhere in $I$ for the specified outgoing profile. Multiplication by any normalized incident energy amplitude therefore has positive norm.

## Simultaneous escape

Choose $c_x>0$ below the minimum outgoing source velocity and $c_j>0$ below the minimum of $2J\sin\theta_j$ on each selected support. Let $P(t)$ require $x>c_xt$, all selected relative sites $n_j>c_j t$, unconverted remaining donors and all environments in their ground states. Every free packet in the specified outgoing channel lies in this growing region with probability tending to one. To check this, first use a smooth energy packet and change variables to source momentum and relative momenta. For $x\le c_xt$ the Fourier phase derivative in the source momentum is bounded away from zero on scale $t+|x|$. For $n_j\le c_jt$ each branch of the sine transform has phase derivative bounded away from zero on scale $t$. Arbitrarily many integrations by parts, with Plancherel in the remaining coordinates, give vanishing omitted norm. There are only finitely many coordinates. Density extends the result to every square-integrable packet in this channel.

For a normalized incident amplitude $f$, use the normalized outgoing test packet with energy amplitude proportional to $s_{qp}f$. Its overlap with the evolving incident state tends in magnitude to $\|s_{qp}f\|$ by the outgoing wave operator. Cauchy–Schwarz then gives
$$
 \liminf_{t\to\infty}\|P(t)e^{-itH}W_-J_p f\|^2
 \ \ge\ \|s_{qp}f\|^2>0 .
$$

Thus the argument needs no assumption that the free channels exhaust all possible final states. It says nothing quantitative about how rapidly collisions redistribute the energy, or whether these labeled pairs would behave like a visible plasma.

## Reflected source

The reflected outcome with the same selected set of separating pairs is also possible. Translate the coordinate so that the first slab starts at zero. Use the negative-energy continuation from [the one-pair reflection proof](production.md) and write $\kappa=\sqrt{Mr}$. For reflection the external waves then both decay into the interaction region. Scale the analytic element by $2\pi v_0(-r)$. In the first contributing term the exponent is $-\kappa$ times
$$
 x_1+x_m+\sum_{\ell<m}|x_{\ell+1}-x_\ell|.
$$
The kernel on the fixed interaction span, including its relative error in internal operator norm, is
$$
 \frac{M}{2\kappa}e^{-\kappa|x-y|}\left[I+O(\kappa^{-1})\right].
$$
The external exponentials have the same relative accuracy, since all relevant internal energies are bounded.

Write $f$ for the farthest selected slab, starting at $a_f$, and $x_*$ for its interaction position. The path length is at least $2x_*$. Exactly $2^{m-1}$ orders increase up to that slab and decrease after it, with equality in the length formula. Each nearer slab can independently be placed before or after the farthest, and its order on that side is forced. Integrating $x_*$ in these terms gives $e^{-2\kappa a_f}(1-e^{-2\kappa L_f})/(2\kappa)$. Each other coordinate contributes its interval length. For all other permutations, split the path at $x_*$. Any backward travel before that point or forward travel afterward adds twice the corresponding length. This excess is positive almost everywhere and independent of $x_*$. After factoring out the farthest integral, dominated convergence makes these permutations negligible, including at contact.

All shortest terms have the same sign and the same positive endpoint overlaps. Consequently the leading scaled expression is
$$
 \left(-\frac M{2\kappa}\right)^{m-1}
 \frac{e^{-2\kappa a_f}}{2\kappa}
 \left[
  2^{m-1}\prod_{j\ne f\ {\rm selected}}L_j
  \prod_{j\ {\rm selected}}\frac{31}{32}\langle\phi_j,\sqrt{2/\pi}\sin\rangle
  +o(1)
 \right].
$$
Indeed any term with $\ell>m$ interactions must also visit the farthest selected slab at least once. Sum over at most $\ell$ choices of such a visit, use the same farthest integral as an upper bound and bound the remaining spatial integrals by $|\mathcal S|^{\ell-1}$. Each kernel costs at most $C/\kappa$ after the exponential is extracted. Summing the geometric tail preserves the displayed leading term. Nontriviality follows. Boundary uniqueness and the outgoing argument with $x<-c_xt$ now apply to this source direction as well.

By testing a countable collection of smooth positive product bumps supported inside rational boxes, one also obtains positive transmitted and reflected mass in every open box of allowed relative momenta for almost every energy. Apply the same proof on rational energy subintervals with a strict velocity margin for each box, and discard the countable union of exceptional null sets. This last statement is about support. It does not prove pointwise positivity of an angular density.
