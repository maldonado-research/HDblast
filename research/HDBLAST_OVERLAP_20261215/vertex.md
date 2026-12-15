# Which heavy combinations can the chiral interaction change directly?

[Study guide](README.md) · [Dirac portal](../HDBLAST_PORTAL_20261215/flavor.md) · [Expansion assumptions](../HDBLAST_MIXING_BOUND_20261215/README.md) · [Free particle–hole mixing](connection.md) · [Checks](vertex.py)

**At a fixed momentum, helicity and charge, the stated Yukawa vertex acts directly on only three of the 160 flavour combinations.** This instantaneous statement holds for split masses. It follows from the operator algebra, even if the visible particles scatter, return to the heavy sector, or become entangled with it. It does not require a memoryless approximation to decay. The other 157 combinations can still change through free evolution, changes of basis and the production mechanism.

## 1. Positive and negative energy spinors

Use a finite box and a mode regulator preserving the stated flavour structure. Work in a spatially flat expanding metric, rescale each Dirac field by $a^{3/2}$ and take the time coordinate to be cosmic proper time. Use the Weyl basis with left component first. Fix comoving wave vector $\mathbf k$ and a two-spinor $\chi_\lambda$ with $\boldsymbol\sigma\cdot\hat{\mathbf k}\chi_\lambda=\lambda\chi_\lambda$, $\lambda=\pm1$. In units of the oscillating field mass $m$ write $p=|\mathbf k|/(am)$, $M_j=\mu r_j$, $h_j=\sqrt{p^2+M_j^2}$ and $v_j=p/h_j$. The free one-particle matrix and real rotation are

$$
 H_j=\begin{pmatrix}-\lambda p&M_j\\ M_j&\lambda p\end{pmatrix},
 \qquad U_j=\begin{pmatrix}s_j&-c_j\\c_j&s_j\end{pmatrix},
 \qquad c_j=\sqrt{\frac{1+\lambda v_j}{2}},\quad
 s_j=\sqrt{\frac{1-\lambda v_j}{2}}.
$$

Indeed $U_j^\dagger H_j U_j=\operatorname{diag}(h_j,-h_j)$. These unit columns use canonical equal-time normalization. In the instantaneous basis, the contribution to the right component of the field at $\mathbf k$ is

$$
 \chi_\lambda\big[c_j a_j(\mathbf k,\lambda)+s_j b_j^\dagger(-\mathbf k,\lambda)\big].
$$

The antiparticle momentum is opposite to the Fourier wave vector of the negative-energy mode. Its spin is opposite to the spin label of the removed negative-energy particle, so the physical helicity is again $\lambda$. A helicity-dependent phase can be absorbed into the antiparticle convention. The two charge sectors therefore have **opposite signs** in the spinor weights at the same physical helicity. No density of final states or on-shell width enters this equal-time identity.

Let $n=\log a$ and $\omega=H_{\rm Hub}/m=gq$. For fixed masses the free generator per e-fold in this basis is $\operatorname{diag}(h_j,-h_j)/\omega-iU_j^\dagger U_j'$. Writing $s_j=\cos\theta_j$, $c_j=\sin\theta_j$ gives

$$
 \theta_j'=-\lambda p M_j/(2h_j^2),\qquad
 -iU_j^\dagger U_j'=i\begin{pmatrix}0&\theta_j'\\-\theta_j'&0\end{pmatrix}.
$$

Dropping this mixing between particle and antiparticle hole is an extra approximation. The [connection estimate](connection.md) retains it. A time-dependent mass induced by a continuous production field would also differentiate $M_j$ and requires a separate analysis.

## 2. A zero commutator for every state

For the interaction $\bar L_\alpha\widetilde H\sum_jY_{\alpha j}\psi_{Rj}$ plus its Hermitian conjugate, the heavy operators at the fixed mode enter only through

$$
 \sum_j Y_{\alpha j}(c_j a_j+s_j b_j^\dagger)
$$

and its adjoint. Spatial convolutions and the two weak components can change the visible operators multiplying this row. They do not add heavy flavour directions. Within each disjoint block of sizes 54, 53 and 53 use a nonzero common Yukawa magnitude. Fixed phases are allowed. The normalized particle and antiparticle bright vectors are proportional to $(Y_j^* c_j)_j$ and $(Y_j s_j)_j$ respectively. Write $Q,\bar Q$ for the complementary projectors over all blocks. Each has rank 157. The rank statement also follows for a general rank-three $Y$ by right multiplication by the invertible diagonal spinor matrices at positive masses. The numerical dispersion estimates use the specified blocks and common magnitudes.

### Comparison of normalized weights

For the [dispersion bound](expansion.md) compare each normalized spinor weight with $r_j/b$ on a block of size $b$. Write $r_\pm=1\pm\Delta/2$, $R_m=r_+/r_-$ and $v=p/h$. The logarithmic slope of $(1-v)/r$ in $r$ is $v+v^2-1$, of magnitude at most one. Thus its maximum divided by its mean under the reference weights is at most $R_m$. For the other sign the logarithmic slope of $1+v$ is $-v(1-v)$, of magnitude at most $1/4$. Its normalized weight divided by $r_j/b$ is at most $R_m^{1/4}/r_-\le R_m$ because $r_+^3r_-\ge1$ for $0\le\Delta\le0.1$ (this product is increasing there). Both signs therefore obey the same variance comparison about the reference mean.

For a column $\mathcal C=(a,b^\dagger)^T$ of canonical fermion operators define $\mathcal N_X=\mathcal C^\dagger X\mathcal C$. The anticommutation relations give

$$
 [\mathcal N_X,\mathcal C]=-X\mathcal C,\qquad
 [\mathcal N_X,\mathcal C^\dagger]=\mathcal C^\dagger X.
$$

Every Hermitian $X$ supported on $\operatorname{diag}(Q,\bar Q^T)$ thus has $[\mathcal N_X,H_{\rm portal}]=0$. The transpose matters since the second column consists of creators. In particular $a^\dagger Qa$ and $b^\dagger\bar Q b$ each commute separately, using $b^T\bar Q^T b^\dagger=157-b^\dagger\bar Q b$. Other modes and purely visible operators commute with these even bilinears. The claim is pointwise in time and does not require tracing over the bath first.

For example, set $F_{ij}=\langle a_j^\dagger a_i\rangle$. With the free particle–hole connection omitted, the exact projected equation for the retained Hamiltonian is

$$
 \frac{d}{dn}\operatorname{tr}(QF)
 =\operatorname{tr}(Q'F)-\frac{i}{gq}\operatorname{tr}(Q[h,F]).
$$

No factorization of higher correlation functions was used. Distinct daughter energies can reveal information about which mass participated over a finite time. This does not alter the instantaneous commutator. A rate equation that resolves those energies may use different effective operators and requires its own check. Additional flavour-dependent interactions, modified kinetic terms, counterterms connecting bright and dark directions, or a regulator that distinguishes columns can also change the result. No renormalized field-theory limit is assumed.

## 3. What the signed production rule requires

Let $\langle\cdot\rangle_i$ denote the equally weighted average over the four charge and helicity sectors, with opposite momenta paired and directions averaged as needed. Put $T=\langle\operatorname{tr}F_i\rangle_i$, $d=\langle\operatorname{tr}(Q_i F_i)\rangle_i$, $P_i=I-Q_i$, $N=160$, $f=157/N$. The production power in the earlier shell law uses $f_{\rm in}=T^-/N$ and the same probability $s$ for every mode at that crossing. The common stress prescription also uses the averaged trace. Equality of the individual spin occupations is unnecessary.

Allow a partner permutation $\pi$ and unitary basis changes $U_i,V_i$ in a prescribed jump on the two-point functions,

$$
 F_i^+=(1-s)U_iF_i^-U_i^\dagger + s(I-G_i),\qquad
 G_i=V_i(F_{\pi(i)}^-)^T V_i^\dagger .
$$

This covers a paired fermionic rotation with zero incoming pair correlations for the specified modes and compatible unitaries. A general choice of matrices in this occupation map need not come from a single canonical rotation. The map preserves $0\preceq F_i\preceq I$. Since $\langle\operatorname{tr}G_i\rangle_i=T^-$, one obtains $T^+-T^-=s(N-2T^-)$ and

$$
 d^+-f(T^+-T^-)
 =(1-s)\langle\operatorname{tr}(Q_iU_iF_i^-U_i^\dagger)\rangle_i
 +s\big[(2f-1)T^-+\langle\operatorname{tr}(P_iG_i)\rangle_i\big]\ge0.
$$

The particle projector need not agree with the transposed antiparticle projector. This is why the signed shell inequality can survive the chiral spinor factors.

**A counterexample with pair coherence.** At degeneracy take one matched bright pair per helicity in $\cos\alpha\,|0\rangle+\sin\alpha\,|a b\rangle$ and all other pairs empty. Use the same real pairing rotation in every mode, increasing that angle by $\theta$ and producing $s=\sin^2\theta$ in each empty mode. Then $d^+=157s$ while $T^+-T^-=(N-1)s+\sin^2(\alpha+\theta)-\sin^2\alpha$. At $\alpha=\pi/8,\theta=\pi/4$ the difference on the left of the inequality equals $f(1-\sqrt2)/2<0$. Pauli exclusion alone cannot justify the jump. A microscopic derivation must explain the treatment of incoming pair coherence.

## 4. Many-body check

Run **OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B vertex.py** with NumPy. The example retains two heavy species, their antiparticles, two visible fermions and a three-level oscillator, giving 192 basis states. It uses the full finite matrices with a reversible Yukawa-like term, visible hopping and density interactions. The evolution uses a fixed total-charge sector and a seeded superposition. The script verifies the commutators, both spinor columns, the Pauli bounds, the free mixing cancellation from [connection.md](connection.md) and the jump example. Using the wrong antiparticle projector or adding an independent flavour row breaks the commutator test as expected.

For positive helicity the sampled change from minimum to maximum total heavy occupation is about 0.182. The particle and antiparticle dark counts also vary, by about 0.0040 and 0.0057, with instantaneous derivatives given entirely by the free term in this static example. The finite Hamiltonian is an algebra check with illustrative parameters. It supplies no cosmological collision rates or measured heating history.
