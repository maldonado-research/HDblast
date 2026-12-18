# Convergence of the two mobile-pair currents

## Result

The two finite-mode methods described below converge to the scattering currents of the infinite model for all four choices here. The bandwidth $W$ is the full range of one pair’s kinetic energy.

| $W$ | Half-line hopping | Simple cubic hopping |
|---:|---:|---:|
| 0.32 | 0.08 | $0.08/3$ |
| 0.96 | 0.24 | 0.08 |

The conclusion applies **at each energy** in $I=[4.999,5.001]$, including 5. It also applies to the flat incident energy density and to any other probability density on $I$.

Write $p_{\sigma,Z}(E,d)$ for an outgoing current. The source direction $\sigma$ is left or right and the converted set $Z$ is $\varnothing,A,B$ or $AB$. Both environments are in their free ground states in these outputs. The incident source comes from the left with both donors prepared. Take $s$ environment sites per donor, counting the ground mode as one of the $s$ modes, and $n$ relative modes per pair. For every $D<\infty$ there are $a>0$, $C_D<\infty$ such that, for all $s\ge2$, $n\ge4$,

$$
\max_{\sigma,Z}\sup_{E\in I,\ 0\le d\le D}
 |p^{s,n}_{\sigma,Z}(E,d)-p_{\sigma,Z}(E,d)|
 \le C_D \exp[-a\min(s,n)].
$$

The same bound applies to the mean kinetic energy of each pair, the donor energy released and the change in source kinetic energy. The exact currents sum to one. The scattered packet has a free outgoing asymptote in these eight channels. With $l$-point Gauss–Legendre integration for the flat packet, an additional error bounded by $C'_D\rho^{-2l}$ for some $\rho>1$ suffices. Ratios of integrated currents converge wherever their limiting denominators are nonzero.

**Scope.** The proof gives a rate class, with no calibrated convergence constants. It does not certify decimal places, correlation signs at finite resolution, floating-point solves or a uniform rate as the gap goes to infinity. Its spectral margins use the specified hopping, geometry and incident window. A moving source in this Hamiltonian and a relative coordinate per pair do not specify a thermal or cosmological process.

The key estimate is a norm bound of $0.93$ (or $0.85$ in the wider band) on reflection from one full slab, including the evanescent amplitudes in an appropriate norm. This controls arbitrary returns across the gap, including at contact. Locality in the discrete coordinates then makes distant boundary modifications exponentially small at the prepared input.

## Model

The source moves on the line with kinetic energy $-\partial_x^2/20$. In each labeled donor space use a prepared state $D$ and a pair space with kinetic operator $T$ and a unit local vector $u$.

* On the half-line, $T=J(2-S-S^*)$ for the unilateral shift $S$ on sites $m\ge1$, and $u=|1\rangle$.
* On the simple cubic lattice, $T=J(6-A)$ for the nearest-neighbor adjacency $A$ on $\mathbb Z^3$, and $u=|0,0,0\rangle$. Only the closed span of polynomials in $T$ applied to $u$ is reached from the prepared donor. It reduces $T$ and contains the entire conversion coupling. Restrict to this cyclic space. Orthogonalizing the polynomial sequence gives unit vectors indexed by $m\ge1$, starting with $u$, in which $T$ is tridiagonal. These indices label basis vectors. Separation is measured in the original lattice.

In both cases $0\le T\le W$ and

$$
 \delta=1/8,\quad b=0\oplus(T-\delta),\quad
 X=|D\rangle\langle u|+|u\rangle\langle D|.
$$

Each environment has sites $j\ge0$, unit bonds, diagonal $(1/8,65/8,65/8,\ldots)$ and operator $h$. Its endpoint reflection is $R=2|0\rangle\langle0|-1$. On the tensor product of the four internal spaces define

$$
 H_f=b_A+b_B+h_A+h_B,\qquad
 H_i=H_f+V_i,\quad V_i=X_iR_i\quad(i=A,B).
$$

The internal operator equals $H_i$ on slab $i$ and $H_f$ elsewhere. The slabs are $[0,L]$ and $[L+d,2L+d]$, $L=9.7$, $d\ge0$. Adding this bounded potential to the kinetic energy defines a self-adjoint Hamiltonian $H$ on the kinetic domain. Denote its free counterpart by $H_0$.

The factorization $h=8B^*B$ with $(Bu)_j=u_{j+1}+u_j/8$ gives ground vector $g_j=\sqrt{63/64}(-1/8)^j$. The nonzero spectrum lies in $[49/8,81/8]$ by the constant Jacobi matrix $8BB^*$. Let $P$ project onto the joint ground state of the environments, with unrestricted donors, and write $C=1-P$. We use $P,C$ as block labels. In the free exteriors these are exactly the propagating and decaying sectors at the energies under study.

## 1. An energy gap inside each slab

The active donor satisfies $b\pm X\ge -c_*$ with $c_*=0.9858$ at $W=0.32$ and $c_*=0.86$ at $W=0.96$. By the Schur complement of the positive pair block, it suffices to show
$$
 \langle u,(T+c_*-\delta)^{-1}u\rangle < c_* .
$$

Put $w=c_*-\delta+W/2$, $A_0=(W/2-T)/J$ and $z=W/(2w)<1$. The first seven moments of $A_0$ at $u$ are counts of returning walks of lengths zero through six. Odd lengths contribute zero by bipartiteness. At even lengths $0,2,4,6$ the counts $m_0,m_2,m_4,m_6$ are $1,1,2,5$ on the half-line (the first four Catalan numbers from paths staying above the boundary) and $1,6,90,1860$ on the cubic lattice (see Section 5). Expanding $(w-JA_0)^{-1}$ through order six and bounding the rest in norm gives
$$
 \langle u,(T+c_*-\delta)^{-1}u\rangle
 \le \frac{1}{w}\left[\sum_{j=0}^3m_{2j}(J/w)^{2j}
                 +\frac{z^7}{1-z}\right] < c_* .
$$
The last inequality is checked with rational arithmetic for all four choices. The argument uses only the bandwidth and these moments, so applies directly to the finite rules of Section 5. The donor floor holds also with $XR$ in place of $\pm X$. Indeed $b+tX$ for $|t|\le1$ is a convex combination of $b\pm X$, and we can use the spectral resolution of the self-adjoint contraction $R$ before including $h$.

For a slab write $H_a=H_f+V$ for its active internal operator. Set $H_{\rm low}=2(W-\delta)+1$ and $H_{\rm high}=49/8-c_*-\delta$. Compression gives
$$
 PH_aP\le H_{\rm low}P,\qquad CH_aC\ge H_{\rm high}C,
 \qquad \|PVC\|\le 1/4 .
$$
The coupling off the ground state has norm at most $2|g_0|\sqrt{1-|g_0|^2}=\sqrt{63}/32$. The interval $(H_{\rm low},H_{\rm high})$ is free of spectrum by eliminating the strictly positive closed block in $H_a-\lambda$ there. Its Schur complement is strictly negative.

Let $P'$ and $C'$ be the lower and upper spectral projections of $H_a$. Then
$$
 \|PC'\|,\ \|CP'\| \le \frac{1/4}{H_{\rm high}-H_{\rm low}} <\alpha .
$$
For example $Z=PC'$ solves $Z(H_a|_{C'})-(PH_aP)Z=PVC C'$ between the indicated subspaces. Integrate the right side between $\exp(tPH_aP)$ and $\exp(-tH_a|_{C'})$ for $t\ge0$. Exchanging high and low gives the other bound.

Use wave numbers
$$
 K=\sqrt{20(E-H_f)},\qquad Q=\sqrt{20(E-H_a)}
$$
positive on propagating modes and positive imaginary on decaying modes. In the respective splittings write $K=p\oplus i\kappa$, $Q=q\oplus i\gamma$. The bounds below follow from the preceding estimates, $-0.25\le H_f\le2(81/8)+2(W-\delta)$ and $H_a\ge-1.25$. Subscripts $-,+$ denote strict lower and upper bounds.

| $W$ | $H_{\rm low}$ | $H_{\rm high}$ | $\alpha$ | $p_-$ | $p_+$ | $\kappa_-$ | $\kappa_+$ | $q_-$ | $q_+$ | $\gamma_-$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.32 | 1.39 | 5.0142 | 0.07 | 9.6 | 10.25 | 4.18 | 17.7 | 8.49 | 11.2 | 0.51 |
| 0.96 | 2.67 | 5.14 | 0.102 | 8.15 | 10.25 | 4.18 | 18.4 | 6.82 | 11.2 | 1.66 |

## 2. One interface, including evanescent waves

Scale every wave amplitude, in either material, by $N=|K|^{1/2}$. Put $U=P+iC$, $Y=N^{-1}QN^{-1}$. Matching value and derivative at a free-to-active interface gives the scaled reflection
$$
 r=N(K+Q)^{-1}(K-Q)N^{-1}=(U+Y)^{-1}(U-Y).
$$
We prove invertibility in the course of the bound. From the active side the reflection is $-r$. The transmissions into and out of the active side are $1+r$ and $1-r$ by continuity.

Use $A\preceq a$ to mean that the four block norms of $A$ in $P,C$ are bounded by the corresponding entries of a nonnegative scalar matrix $a$. Such bounds add and multiply by the triangle inequality. They imply $\|A\|\le\|a\|_2$ by taking the two component norms of an input.

To control the interface without assuming commutation of $K$ and $Q$, let $F=K-Q$. Then
$$
 KF+FQ=20V .
$$
In the mixed row splitting $P,C$ and column splitting $P',C'$, the four norm bounds for $F$ are
$$
 \begin{pmatrix}a&b_1\\c_1&f\end{pmatrix}
 =
 \begin{pmatrix}
 20/(p_-+q_-)&20(1/4+\alpha)/p_-\\
 20(1/4+\alpha)/q_-&20/(\kappa_-+\gamma_-)
 \end{pmatrix}.
$$

Indeed $\|PVC'\|,\|CVP'\|\le1/4+\alpha$ by inserting $P+C$ after $V$. In the open-open and mixed equations integrate the right side between $e^{-tK}$ and $e^{-tQ}$ on the selected subspaces. An imaginary wave number contributes a unitary factor and the real ones provide decay. In the closed-closed equation first divide by $i$. The same estimates apply to $F^*$ by using $K^*,Q^*$ in the identity.

Inserting $P'+C'$ gives
$$
 \|PFP\|\le a+b_1\alpha,\qquad
 \|PFC\|,\|CFP\|\le a\alpha+b_1,\qquad
 \|CFC\|\le f+c_1\alpha<\ell.
$$
Thus $\|PYP-P\|<e_p$ and the two mixed blocks of $Y$ have norm below $e_m$, dividing the first two bounds above by $p_-$ and $\sqrt{p_-\kappa_-}$ respectively.

On $C$ put $B_c=C(\operatorname{Im}Q)C$. We have $B_c\ge \gamma_-(1-\alpha^2)C>\beta C$ and $\|\kappa-B_c\|<\ell$. Thus
$$
 t\kappa\le B_c\le 2.04\kappa,
 \qquad t<\beta/(\beta+\ell),\quad 1+\ell/\kappa_-<2.04.
$$
Also $\|C(\operatorname{Re} Q)C\|\le q_+\alpha^2$. For $D_c=\kappa^{-1/2}B_c\kappa^{-1/2}$ this proves
$$
 t\le D_c\le 2.04,\qquad
 \|CYC-iD_c\|\le q_+\alpha^2/\kappa_-<e_c .
$$

| $W$ | $\ell$ | $\beta$ | $t$ | $e_p$ | $e_m$ | $e_c$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.32 | 4.32 | 0.507 | 0.1 | 0.121 | 0.12 | 0.014 |
| 0.96 | 3.54 | 1.64 | 0.31 | 0.18 | 0.18 | 0.03 |

Separate $Y_0=PYP\oplus iD_c$ and $Y-Y_0\preceq e$. Define scalar matrices
$$
 e=\begin{pmatrix}0&e_m\\e_m&e_c\end{pmatrix},\qquad
 u_*=\operatorname{diag}\left(\frac1{2-e_p},\frac1{1+t}\right),\qquad
 r_0=\operatorname{diag}\left(\frac{e_p}{2-e_p},\frac{1-t}{1+t}\right).
$$
The inverse of $U+Y_0$ is dominated by $u_*$. Its reflection is dominated by $r_0$ since $2.04<1/t$. The row sums of $u_*e$ are below one, so a Neumann series in $(U+Y_0)^{-1}(Y-Y_0)$ converges. In the reflection equation the correction is $-(U+Y_0)^{-1}(Y-Y_0)(1+r)$. Consequently $r\preceq r_*$ for either matrix in the following display, taken in increasing order of bandwidth.
$$
 r_* =
 \begin{pmatrix}0.075&0.12\\0.12&0.86\end{pmatrix}
 \quad\text{or}\quad
 \begin{pmatrix}0.12&0.16\\0.16&0.59\end{pmatrix}.
$$
Indeed $r_0+u_*e(1+r_*)\le r_*$ entrywise, with $1$ the two-by-two identity here. Their norms are below 0.88 and 0.65 respectively.

## 3. Two faces and then two slabs

The scaled propagation inside a slab is $G=N e^{iLQ}N^{-1}$. On $C'$ the unscaled propagator has norm at most $e^{-\gamma_- L}<\tau$ with $\tau=0.0072$ or $0.000001$. On $P'$ it is unitary. In $P,C$ the unscaled diagonal blocks have bounds $1,\alpha^2+\tau$ and both off-diagonal blocks have bound $\alpha(1+\tau)$. Using the upper and lower bounds for $p,\kappa$ to scale gives
$$
 G\preceq g_*=
 \begin{pmatrix}1.04&0.112\\0.112&0.026\end{pmatrix}
 \quad\text{or}\quad
 \begin{pmatrix}1.13&0.165\\0.165&0.024\end{pmatrix}.
$$
Their norms are below 1.06 and 1.16 respectively. Since $0.88\times1.06<1$ and $0.65\times1.16<1$, the internal return series converges. For exterior incidence $v$ from one side only, the forward amplitude just inside is $w=(1-rGrG)^{-1}(1+r)v$. The returning amplitude at that face is $-GrGw$. Thus the full slab reflection and transmission are
$$
 \mathcal R=r-(1-r)GrG(1-rGrG)^{-1}(1+r),\qquad
 \mathcal T=(1-r)G(1-rGrG)^{-1}(1+r).
$$
These formulas work for incidence from either side. With $s_*=g_*r_*g_*$ the reflection satisfies
$$
 \mathcal R\preceq
 r_*+(1+r_*)s_*(1-r_*s_*)^{-1}(1+r_*)
 \le \begin{pmatrix}0.22&0.17\\0.17&0.88\end{pmatrix},
 \quad\text{or}\quad
 \begin{pmatrix}0.44&0.27\\0.27&0.63\end{pmatrix}.
$$
Thus $\|\mathcal R\|<0.93$ in the narrower band and $\|\mathcal R\|<0.85$ in the wider band. The inequalities are scalar arithmetic, reproduced in [check.py](check.py) by exact fractions.

Across a gap $F_d=e^{idK}$ has norm at most one in the same scaled amplitudes. If $x,y$ are the gap inputs to A and B, and $v_L,v_R$ the outer inputs, matching gives
$$
 x=F_d(\mathcal R_B y+\mathcal T_B v_R),\qquad
 y=F_d(\mathcal R_A x+\mathcal T_A v_L).
$$
The off-diagonal operator on $(x,y)$ has norm below $0.93$. This proves uniform inversion even at $d=0$. The exterior outputs at the faces are $\mathcal R_A v_L+\mathcal T_A x$ and $\mathcal R_B v_R+\mathcal T_B y$. Only their $P$ components propagate. This construction avoids any inverse of a sine or cosine that could vanish at isolated real wave numbers. Finite schemes using those functions give the same matched outputs by uniqueness wherever their formulas are defined. At a singular parametrization the theorem refers to the continuous matched solution.

## 4. Identification with packet scattering

Take a unit input $v_L=|D,D\rangle\otimes g\otimes g$ and $v_R=0$, in the scaled coordinates. For each direction project the open output onto a specified converted set of donors and take its squared norm. This defines $p_{\sigma,Z}$. The scaling $N$ weights each open amplitude by the square root of its wave number. Thus with incident unscaled amplitude one this is precisely the sum of outgoing squared amplitudes weighted by the ratio of outgoing to incident wave number.

Here is a direct packet justification in the infinite-dimensional system. All coefficients constructed above are bounded analytic functions of $E$ near $I$ for fixed finite $d$. Each root uses a separate holomorphic branch near the two disjoint spectral bands. For $N$ continue the positive fourth roots of $20(E-H_f)$ on $P$ and $20(H_f-E)$ on $C$. The convergent inverses remain invertible in a neighborhood by continuity. Propagation to points inside the slabs and gap uses only bounded intervals.

Integrate the matched waves against a smooth, compactly supported energy amplitude in the interior of $I$, with the extra factor $e^{-itE}\sqrt{20/(4\pi)}$. In ordinary amplitudes this gives each free open plane wave the energy normalization $1/\sqrt{2\pi v}$, $v=2p/20$. Phases are measured from the respective faces, which translates the free packets by fixed distances. Fourier transformation in the source coordinate and the spectral theorem for $H_f$ give free packet norm squared equal to the integral of squared scaled amplitudes. The two source signs are orthogonal.

The matched integral solves the Schrödinger equation. In each finite interval the integral and its first two spatial derivatives converge in norm. In a closed exterior the same derivatives are bounded by a constant times $e^{-4.18y}$ at distance $y$ from the face. For the open exterior waves the full-line Fourier packets belong to the kinetic domain since their momenta are bounded. Value and derivative match at every face, so the piecewise solution belongs to that domain globally. The same bounds permit the time derivative under the integral.

The interior and closed exterior parts vanish in norm at both time infinities by the vector-valued Riemann–Lebesgue lemma on those regions. For an open free packet the norm on the wrong half-line tends to zero. Indeed the momenta are uniformly separated from zero. Approximate its free momentum amplitude in norm by smooth finite sums of products supported away from zero with the same momentum sign. Repeated integration by parts in momentum on the wrong half-line gives bounds of every inverse power of $|t|+|x|$ for large $|t|$, up to a fixed spatial translation. Thus at negative times the solution tends to the freely incoming packet and at positive times to the freely outgoing packet.

Norm conservation and density give the same scattering identification for any square-integrable energy amplitude supported on $I$. Testing all such amplitudes and using continuity yields $\sum_{\sigma,Z} p_{\sigma,Z}=1$ at every energy. In particular the incoming state has no additional outgoing norm to assign to other channels. This proof concerns these incident packets and does not assert completeness at unrelated energies.

The free pair component also leaves each fixed finite set of relative sites. For the cubic model its free dispersion on the torus is $2J\sum_{k=1}^3(1-\cos\theta_k)$ and for the half-line the sine transform gives $2J(1-\cos\theta)$. For each fixed site the oscillatory integral tends to zero by approximation with smooth functions supported away from the finite set of stationary momenta, followed by integration by parts. Approximation by finite sums of tensor products extends the claim to packets entangled with all remaining coordinates. This interpretation refers to the infinite free output, without taking large-time limits in artificial finite chains.

## 5. Which finite grids are covered?

### Pair

In the tridiagonal representation retain the first $n$ basis vectors. The ordinary compression gives Gauss quadrature for the spectral measure at $u$. Diagonalizing that matrix gives its eigenvalues and the weights given by squared first components. In fact a path starting and ending at the first site needs at least $2n$ steps to visit the first omitted one. Thus moments through degree $2n-1$ agree. This also gives the familiar half-line nodes $2J(1+x)$ with weights $2w_x/\pi$ for Gauss–Chebyshev of the second kind.

For the cubic model the adjacency moments count walks returning to the origin. Odd moments vanish and
$$
 \langle u,A^{2k}u\rangle
 =\sum_{i+j+l=k}\frac{(2k)!}{(i!j!l!)^2}.
$$
The three pairs of opposite directions must have equal counts. Orthogonalizing these moments or applying the nearest-neighbor matrix repeatedly to a unit origin vector gives the same Jacobi coefficients, up to basis signs. A cube of radius $n-1$ suffices for the first $n$ basis vectors since each step increases distance by at most one.

The second rule lowers the last diagonal to give eigenvalue zero, leaving the other coefficients intact. The first $n-1$ block is strictly positive since the uncompressed kinetic energy has no square-integrable zero mode. The ordinary compression is likewise strictly positive. Setting the Schur complement of that block to zero gives the required diagonal, a positive semidefinite matrix and upper bound $W$ by comparison with the compression. For the half-line that last diagonal is $J(n-1)/n$. This Radau rule preserves moments through degree $2n-2$, the first changed diagonal requiring at least $2n-1$ steps. The zero node is a feature of the finite approximation.

Both rules therefore satisfy the strict donor bound of Section 1 for every $n\ge4$, since $2n-2\ge6$.

### Environment

Retain $s$ sites $0,\ldots,s-1$ and replace the last diagonal by 8. This is $8B_s^* B_s$ with the first $s-1$ rows of the difference operator $B$ above, restricted to the $s$ columns. It has normalized truncated ground state $g^{(s)}$ with
$$
 |g^{(s)}_0|^2=\frac{63/64}{1-64^{-s}} .
$$
The $s-1$ nonzero modes are those of $8B_sB_s^*$, a constant Jacobi matrix. For $k=1,\ldots,s-1$ put $x_k=\cos(k\pi/s)$, $w_k=(\pi/s)\sin^2(k\pi/s)$ and $\lambda_k=65/8+2x_k$. A normalized sine eigenvector of $8B_sB_s^*$ lifts by $\sqrt{8/\lambda_k} B_s^*$ to a unit eigenvector of $h_s$. Its squared endpoint coefficient is exactly $w_k/(4\pi\lambda_k)$.

Thus with $s-1$ environment continuum nodes the spectral rule using the infinite ground coefficient $\sqrt{63/64}$ differs from this finite site matrix in just that one endpoint coefficient, after choosing eigenvector signs. Its operator $2vv^*-1$ differs from the finite site reflection in norm by $O(64^{-s})$. This is an exact relation between the rules. It explains part of their close agreement. The proof first uses the exact finite site reflection. Its off-diagonal ground coupling is no larger than for the infinite chain, since $|g^{(s)}_0|^2\ge63/64$. The modified endpoint satisfies $\|v\|\le1$, so $2vv^*-1$ is still a self-adjoint contraction. Its off-diagonal coupling is even smaller, since only the positive ground coefficient decreases. The bounds of Sections 1 to 3 thus hold for both rules for every $s\ge2$. We include the small change of endpoint coefficient at the end of the convergence estimate.

## 6. Why the mode error is exponentially small

All operators can be compared on one Hilbert space. Extend each finite Jacobi matrix by a detached tail equal to the compression of the original infinite matrix on the omitted sites. This cuts one bond and possibly changes one diagonal per coordinate. The tail pair energies stay in $[0,W]$ before subtraction of $\delta$, and the tail environment energies in $[49/8,81/8]$. The prepared input evolves inside the finite tensor product. The detached tails leave all bounds of Sections 1 to 3 valid for $s\ge2$, $n\ge4$. In particular $P$ for the extended system uses $g^{(s)}$ in place of $g$.

Set the prepared index to zero on each donor and let $r$ now denote the sum of the four nonnegative site indices. For $b>0$ take a bounded diagonal weight
$$
 M_R=\exp[b\min(r,R)],\qquad R\ge s+n .
$$
The following argument uses constants uniform in the cutoff $R$, all grids with $s\ge2$, $n\ge4$, real $E\in I$ and $0\le d\le D$.

For a basic internal operator $A$ (a kinetic term, a donor projection, an environment term, an interaction, or their indicated sums), write $A'$ for its finite version with detached tails. Both move the summed index by at most one, have uniformly bounded entries and a uniformly bounded number of nonzero entries per row and column. Row and column sum bounds give
$$
 \|M_R A M_R^{-1}-A\|=O(b)
$$
for small $b$, and likewise for $A'$. The changed columns lie at indices $r\ge \min(s,n)-2$, so
$$
 \|(A'-A)M_R^{-1}\| \le C e^{-b\min(s,n)} .
 \tag{1}
$$

These two estimates persist for every operator used in matching, after choosing $b$ sufficiently small. Here are the details.

* Sums and products preserve the conjugation estimate by expansion. For the difference of products use $A'(B'-B)+(A'-A)B$. In the second term insert $M_R^{-1}M_R$ between the factors before multiplying on the right by $M_R^{-1}$.
* For uniformly bounded inverses the conjugation estimate follows by the Neumann series around the original inverse. For (1) use $A'^{-1}-A^{-1}=A'^{-1}(A-A')A^{-1}$ and the bounded conjugated inverse.
* All required spectral functions of the basic self-adjoint operators use contours a fixed positive distance from their spectra. One may use separate contours around the low and high bands. This includes the projection $P$, the wave numbers and $N^{\pm1}$, and propagation over each interval. In the Cauchy formula apply the inverse estimate to the resolvent on the contours and integrate. The scalar functions are uniformly bounded there for the bounded lengths being used.

These operations form a finite sequence. The inverses in Sections 2 and 3 have uniform bounds by their convergent series. The same argument applies to the two-direction block operators by repeating $M_R$ on both components. This proves (1) for the maps from incident data to outgoing open amplitudes. It also proves (1) after appending a donor-sector projection or the kinetic energy of a pair extended by zero on $D$.

The incoming ground product has bounded weighted norm for $b<\log 8$, and replacing it by the normalized finite product changes it in unweighted norm by $O(8^{-s})$. Applying (1) and the ordinary boundedness of the matching maps gives an outgoing vector error $O_D(e^{-b\min(s,n)})$. Squaring sector norms gives the stated current error. Inner products with the pair kinetic operators satisfy the same bound. The donor energy released is $\delta$ times the mean number of converted donors. The change in source kinetic energy on a free output is minus its internal energy because the incoming internal energy was zero. Hence these means also converge at the stated rate.

Finally the $O(64^{-s})$ change for the spectral environment rule can be propagated in ordinary operator norm. The same product, inverse and contour arguments without weights give a Lipschitz bound by the uniform inverse estimates for both endpoints. No spatial locality of this last perturbation is required. This completes the mode estimate for both rules. It uses convergence on a localized input and makes no operator-norm claim for arbitrary states placed next to a moving truncation boundary.

## 7. Incident energy integration

The same spectral gaps and inverse bounds give a common complex neighborhood of $I$ on which the exact and finite matching formulas are bounded and holomorphic in $E$, uniformly for $0\le d\le D$. Indeed the scalar functions on the fixed spectral contours change by $O_D(|\Delta E|)$ for small complex energy shifts. Each of the finitely many inversions persists by the Neumann series. For an analytic output vector $f(z)$ a current continues as $\langle f(\bar z),f(z)\rangle$ with the inner product linear in its second entry. The analogous continuation works for a bounded kinetic observable.

Rescale $I$ to $[-1,1]$ and take a closed Bernstein ellipse of parameter $\rho>1$ in this neighborhood. Polynomial approximation of degree $2l-1$ then has uniform error $O_D(\rho^{-2l})$, by expanding the analytic function at $(w+w^{-1})/2$ in a Laurent series on the corresponding annulus and bounding its tail. The normalized Gauss–Legendre weights are positive and sum to one and the rule integrates that polynomial exactly. The error is therefore at most twice the approximation error. For an arbitrary incident density the mode estimate alone passes through integration by its uniformity. A fixed low-order energy rule still has its own integration error.

Run `python3 -I -B check.py` in this directory to reproduce the rational bounds. The checker verifies the binding inequalities, wave-number margins, block estimates and scalar matrix comparisons. It does not evaluate the continuum currents.
