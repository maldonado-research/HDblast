# How fast can resonant scattering change a count?

[Moment code](rates.py) · [Values](rates.csv) · [Sharper bound](projector.md) · [Independent oscillator calculation](fock.md)

## Fixed background and time convention

Use the [outgoing quantum state](../HDBLAST_ACTIVATION_20261228/phase.md) of one real conformally coupled scalar on the round three-sphere. The last activation ends at $R_f$. From there to $R=4$ use the unmodified background histories. For receiver proper time $\tau$ and emitter time $u$ the available conformal duration is

$$
 L=\int_{\tau_f}^{\tau_4}d\tau/R
   =\int_{u_f}^{u_4}\frac{d\tau/du}{R(u)}du.
$$

[Clock reconstruction](clock.py) uses the last Hermite zero of the threshold function, a spline root at 4 and a spline integral of the lapse divided by the radius. Each monotone path gives $\Delta\tau/4<L<\Delta\tau/R_f$. We keep the free basis at 4. In these variables frequency $n$ has $n^2$ independent real standing waves. A free time shift rotates the ratio $z_n$ by a phase linear in $n$. Resonant answers below are invariant under it. For the [short switched interaction](switching.md) the position of the window relative to the phases matters.

## Local interaction and its resonant part

In four spacetime dimensions the factors of $R$ cancel from the quartic of the rescaled field $q=R\chi$. Take a hypothetical $\lambda g(\eta):q^4:/4!$ interaction density per unit volume of the unit sphere, normal ordered in the free vacuum. Use $q=\sum_i Y_i X_i/\sqrt{2n_i}$ with $X_i=a_i e^{-in_i\eta}+a_i^\dagger e^{in_i\eta}$ and $Y_i$ real orthonormal in the volume measure. Set $\Omega=2\pi^2$, $f_i=\sqrt{\Omega/n_i}\,Y_i$,
$T_{ijkl}=\int f_i f_j f_k f_l\,dV/\Omega$ and $U=8\Omega$. Then

$$
 H_I(\eta)=\frac{\lambda g(\eta)}{12 U}\sum T_{ijkl}:X_iX_jX_kX_l: .
$$

Keep only zero free frequency in the operator product. A $3\leftrightarrow1$ resonance would require an outgoing harmonic of degree $n_1+n_2+n_3-1$ from a product of degree at most $n_1+n_2+n_3-3$. It vanishes by orthogonality. Six choices of the two creators remain. The ordered, dimensionless generator is

$$
 h=\tfrac12\sum_{n_i+n_j=n_k+n_l}T_{ijkl}a_i^\dagger a_j^\dagger a_k a_l,\qquad
 {\cal U}_{\rm res}=e^{-ith},\quad t=\lambda L/U
$$

for $\int g\,d\eta=L$. This **defines** the resonant model. It retains Bose factors, coherent interference, forward and inverse transfers, all angular waves and the complete free energy and particle count distributions. It excludes number-changing processes. It is the secular part of the vertex, with no long-time approximation justified for these short histories. The full pulse test below directly measures the error at leading order.

## Moments with no occupation truncation

Write $a_i=u_n b_i+v_n b_i^\dagger$ where the incident state is the $b$ vacuum,
$u_n=(1-|z_n|^2)^{-1/2}$, $v_n=u_n\bar z_n$, $\nu_n=|v_n|^2$. The parity of the homogeneous oscillator is unchanged by this squeeze. Set
$A=\sum n\nu_n$, $W_n=2n^2\nu_n(1+\nu_n)$ and $D_n=1/2+\nu_n+2A/n$.

Acting on the incident state gives zero, two and four $b$ excitations. The scalar part is $\langle h\rangle=A^2+\sum W_n/4$. The two-creator coefficient at a single oscillator is $u_n v_n D_n$. Indeed a contraction within one side of the vertex forces both levels on the other side to agree with it by resonance and rotational invariance. The two such contractions give $(u_n^2+|v_n|^2)u_n v_n/2$. The four cross contractions give $2Au_n v_n/n$ using $\sum_{i:n_i=m} f_i^2=m$. Consequently

$$
 {\rm Var}(h)=\sum W_n D_n^2+Q,\qquad
 ({\rm Cov}(h,C),{\rm Cov}(h,E))=\sum W_n D_n(1,n).
$$

Here $C$ is count and $E$ is free conformal excitation energy. Both act on this state with at most two creators. Subtracting $\alpha C+\gamma E$ preserves all count laws. Weighted least squares of $D_n$ on $(1,n)$ gives the first variance bound in [rates.csv](rates.csv). The [count-conditioned calculation](projector.md) improves it by choosing a separate line for each count.

## The four-excitation norm

Summing $T^2$ over angular indices with four specified levels gives the integral of the product of four $SU(2)$ characters by the [addition theorem](projector.md). For $a+b=c+d=s$ the number of common representations is $\min(a,b,c,d)$. For each ordered pair $i=(a,b)$ of levels define $A_i=u_a u_b$, $B_i=v_a v_b$, $m_i=\min(a,b)$. Use $i,j$ here for level pairs summing to $s$. Then

$$
 Q=\sum_s\left\{
 \tfrac12\sum_{i,j}\min(m_i,m_j)|A_i B_j+B_i A_j|^2
 +4\sum_i m_i|A_i B_i|^2\right\}.
$$

To see the combinatorics, symmetrize the four creators. For each valid partition of the four labeled legs into two pairs, the coefficient is $T(A_i B_j+B_i A_j)/12$. Its squared norm includes $4!$. The three partition squares give the first sum. A second partition is possible only for equal unordered level pairs. There are two orderings with two valid partitions for distinct repeated levels, or one ordering with three partitions for four equal levels. The extra interference gives the second sum. For computation expand the minimum as $\sum_{r\ge1}1_{m_i\ge r}1_{m_j\ge r}$. The first sum becomes a sum of products of tails of $A_i^2,|B_i|^2$ plus the squared modulus of the tail of $A_i B_i$. This costs order $M^2$ for $M$ levels.

## A parity witness

The incident oscillator $n=1$ has even count with certainty. In the four-excitation term one homogeneous leg can occur with $1+d=b+c$, $b,c\ge2$. Three homogeneous legs are impossible with one nonconstant harmonic. For the projector $P$ onto odd count,

$$
 \Pr_{\rm res}(\mathrm{odd})=t^2 K+O(t^3),\qquad
 K=\|P h\psi\|^2=2\sum_{b,c\ge2,\ d=b+c-1\le M}
 |u_1 u_d v_b v_c+v_1 v_d u_b u_c|^2 .
$$

The sum orders $b,c$. The column random_phase drops the cross term, equivalent here to averaging independent uniform squeeze phases for each level. The column unit_curvature is $K(L/U)^2$, the coefficient of $\lambda^2$. A coefficient is not a finite-time bound. The separate ceiling follows from the path length of a normalized state under the phase-subtracted generator. The [first active sectors](block.md) illustrate why initial cancellation need not persist.

In a free thermal product at matched mean $E$, the inverse temperature $\beta$ solves $\sum n^3/(\exp(\beta n)-1)=\langle E\rangle$. Summing the geometric count law over odd counts gives $p_*=1/(1+\exp\beta)$. For any candidate count law, total variation is at least $|p_{\rm odd}-p_*|$. This single event can rule out the earlier four-mode criterion. It cannot establish equilibrium even if it agrees.
