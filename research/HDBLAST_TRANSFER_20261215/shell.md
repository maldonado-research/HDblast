# A decay above threshold with a bound on switching work

[Study](README.md) · [Resonant solution](resonant.md) · [Grid calculation](grid.md) · [Checks](shell.py)

The resonant model allows a gain in energy transfer without net input from the pulse. A natural objection is that discarded momenta could dominate during a long pulse. In one finite one-dimensional model we can bound that error without discarding any inverse reactions. This gives two examples of different behavior with the same isolated decay spectrum.

**Result.** The full calculation here uses a smaller coupling than the separate examples in grid.md. In model F below, average over finished pulses with exposure uniform from zero to $20\pi$. Relative to no scattering, the final mean daughter energy increases by **more than 13% of the total initial donor energy**. The absolute net work of the pulse is below $2\times10^{-8}$ of the initial energy in either run. These are sufficient bounds for very weak, very long interactions in a finite box. They are dimensionless. They make no prediction of a reheating time.

## 1. Momentum and energy

Use the [two-family interaction](../HDBLAST_WINDOW_20261215/scattering.md) on one momentum axis with $m$ a multiple of eight and volume $m$. The nodes $j/m$ are in cycles per unit length, without periodic wrap in momentum. There is one donor in each family at $q$ and $-q$, $q=3/8$. The outgoing species $b_i,c_i,d_i$ all have unit mass and energy $e(p)=\sqrt{1+4\pi^2p^2}$. Take the donor mass $\mu$ and single prepared energy $E$ to be

$$
 E=1+e(q),\qquad \mu=\sqrt{2E}>2,\qquad
 \sqrt{\mu^2+4\pi^2q^2}=E .
$$

Both decays are kinematically open. The full Hamiltonian is $H_0+\gamma g(t)V$ where $H_0$ is the free energy, $g=\sin^2(\pi t/T)$ between zero and $T$ and zero outside. The dimensionless operator $V$ has unit cubic strength and relative scattering strength $\kappa\ge0$. The cubic amplitude for $a(Q)\leftrightarrow b(k)c(Q-k)$ is
$\sqrt{P_{1/2}(Q)b(k)c(Q-k)/m}$. The scattering amplitude for $c_1(p)c_2(r)\leftrightarrow d_1(u)d_2(p+r-u)$ is
$\kappa\sqrt{P_{3/4}(p)P_{3/4}(r)n(u)P_{7/4}(p+r-u)}/m$.
As before, $P_R(x)=\max(0,\min(1,2-|x|/R))$ and $n(x)=4(1-4|x|)_+$. In B the two cubic profiles $(b,c)$ are $(n,P_{3/4})$, in F they are exchanged. All modes accessible via the inverse process are present.

Let $P$ project on the states connected to the input by **successive energy-matched vertices**. Strict convexity gives exactly two possible matching splits of a prepared donor, the permutations of $(0,\pm q)$. Only one survives the narrow filter.

* In B the boson is at rest. The two produced fermions have momenta $q,-q$. Matching their energy would require $|u|=q$, outside the narrow $d_1$ support. The four states in $P$ evolve as two independent conversions, even when scattering is available elsewhere.
* In F both fermions are at rest. Their unique matched scattering sends both redirected fermions to rest. The reverse process has the same uniqueness. Including the redirected state gives the five states of [the resonant model](resonant.md). The common cubic amplitude is $a_m=2/\sqrt m$. The scattering amplitude is $2\kappa/m$. Thus the dimensionless exposure and relative coupling are

$$
 x=\gamma a_m T/2,\qquad \ell=\kappa/\sqrt m .
$$

Other states can have the same total energy as the input. Define the matched subspace using the possible links, keeping the fifth state in F even when its coupling is set to zero. No global gap is required.

## 2. A leakage estimate using only one-step transitions

On this sector $\|V\|\le B=2+3\kappa/2$. Indeed, in each family the donor-to-pair map takes different donors to orthogonal vectors of norm at most one since $\sum n/m=1$. For scattering each fixed total momentum gives an outer product of norm at most $\kappa\sqrt{9/4}$, from $\sum P_{3/4}/m=9/4$, $\sum n/m=1$ and the other two factors at most one. Spectator momenta label orthogonal blocks. These estimates include the adjoints since each conversion plus its adjoint has an off-diagonal block form.

Every nonzero free-energy difference on an edge from $P$ to its complement has magnitude at least $6/m^2$.

* For decay let $z$ be the signed momentum of the narrow product in the direction of the parent. The defect $e(z)+e(q-z)-E$ is strictly convex, zero at zero and below $-1/4$ at $1/4$. On $[0,1/4]$ it lies below the chord, and to the left of zero above its extension. Its magnitude is therefore at least $|z|$ on the support, hence at least $1/m$ away from the selected state. Recombination of the selected pair restores its parent uniquely.
* In F an unmatched scattering or reverse scattering has defect magnitude $2(e(u)-1)=8\pi^2u^2/(e(u)+1)$ for $1/m\le |u|\le3/2$. This is at least $6/m^2$. In B the defect is at least $2(e(q)-e(1/4))>1$.

Put $D=H_0-2E$, $K=PVP$ and $R=D^+(1-P)VP$ with the inverse taken only on nonzero free differences. Then $DR=(1-P)VP$ and $\|R\|\le m^2 B/6$. Starting in $P$, remove the common free phase. Compare the full evolution to $u(t)$ generated by $\gamma g K$. With $U(T,t)$ the exact propagator of $D+\gamma gV$, the vector error is bounded by the norm of
$$
 \gamma\int_0^T g(t)\,U(T,t)DRu(t)\,dt .
$$
Using $\partial_t U(T,t)=iU(T,t)(D+\gamma gV)$ and integrating by parts leaves no endpoint term. Since $\int|g'|=2$, $\int g^2=3T/8$ and $\|K\|\le B$, the norm error is at most

$$
 \boxed{\displaystyle \eta=\frac{\gamma m^2 B}{6}
 \left(2+\frac{3 x B}{2a_m}\right).}
$$

The method uses the same cancellation of rapidly oscillating amplitudes that underlies quantitative rotating-wave estimates. For related methods see [Burgarth et al.](https://arxiv.org/abs/2301.02269) and [Balmaseda et al.](https://arxiv.org/abs/2608.31090). Here the generator is a finite matrix. Bounding only the directly accessed energy differences avoids assumptions about remote degeneracies.

## 3. Energy after the pulse

Let $O$ measure free energy of all daughters divided by $2E$. On $P$, $O=N/2$ and its spectrum lies in $[0,1]$. On the full sector $0\le O<14$ since there are at most four daughters, $|p|\le7/2$, $e(p)<23$ and $2E>7$. Both $P$ and $O$ are diagonal in the occupation basis. The difference in expectations of $POP$ is at most $\eta$ by the trace distance between pure states. Energy in the complement contributes between zero and $14\eta^2$. Finally the pulse work obeys
$$
 W=\gamma\int_0^T \dot g\,\langle V\rangle dt
 =\langle H_0\rangle_T-2E,\qquad |W|\le2\gamma B.
$$

Choose $m=8$, $\kappa=\sqrt8$ or zero, $0<\gamma\le10^{-8}$. For $0\le x\le20\pi$, $B<7$, $a_m>0.7$ give $\eta<0.00071$. The work bound follows from $2E>7$. The no-scattering projected fraction averages to $1/2$. For F with scattering, $\ell=1$ and the projected long mean is $43/68$. The uniform mean at finite $X=20\pi$ differs from this by less than $1/X$. In the finite formula for $\overline N_X$, both $2\omega_\pm$ and the sum and difference frequencies exceed one. The sum of absolute coefficients of the two squared terms is at most one, and that of the cross terms is $4p_+p_-\le1$. Divide by two for the energy fraction. A signed estimate gives a stronger conclusion. For $\ell=1$, $2.135<\omega_+<2.136$ and $0.662<\omega_-<0.663$. Thus $10(\omega_++\omega_-)$ lies in $(27.9,28)$ and $10(\omega_+-\omega_-)$ in $(14.7,14.8)$. At $X=20\pi$ the sum sine is negative and the difference sine is below $-0.9$. Both cross coefficients are positive, with the difference coefficient above $0.60$. The magnitudes of the two single-frequency coefficients are below $0.03$ and $0.40$. Thus the sinc sum subtracted from the long count is bounded above by
$$
 X^{-1}(0.03/4+0.40/1.32-0.60\cdot0.9/1.48)<0.
$$
The projected finite mean therefore exceeds $43/68$. Even allowing for the other momenta, the full F gain exceeds
$$
 \frac{43}{68}-\frac12-2(0.00071)-14(0.00071)^2>0.13 .
$$
The corresponding absolute change in B is at most $2(0.00071)+14(0.00071)^2$. The same two families can behave quite differently once their scattering channels are resolved. The projected gain in F near a return can be much larger than the mean.

## 4. A limitation from dilution

Keep $\kappa>0$ fixed and increase $m$. At fixed exposure the projected scattering effect vanishes because $\ell=\kappa/\sqrt m$. If the maximum exposure also grows, the [joint limit](resonant.md) instead depends on $\tau=\lim\kappa X/\sqrt m$. For example, take $\gamma=o(m^{-3})$, $X=\tau\sqrt m/\kappa$ for fixed positive $\tau$. Then $\eta\to0$ uniformly, the work tends to zero, and the mean retained fraction in F tends to
$$
 \frac58-\frac18\operatorname{sinc}(\sqrt2\,\tau).
$$

This requires very long coherence. The largest duration grows like $m/\gamma$. There are only two donors and their density goes to zero. This example does **not** establish a gain in a finite-density plasma. A larger incoming population, expanding physical momenta and dephasing can all change which channels remain matched.
