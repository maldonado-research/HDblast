# How can a full-rank decay matrix still delay energy transfer?

[Study guide](README.md) · [Pauli leakage](leakage.md) · [Earlier rotating proof](../HDBLAST_MIXING_BOUND_20261215/rotation.md) · [Checks](spectrum.py)

**Every direction can have a nonzero decay rate while most directions couple very weakly.** For a centered rectangular resolution window we control the combined rate outside a small subspace, the coupling across its boundary and its rotation as momenta redshift. In one example these estimates exclude 99% visible energy through a scale factor of **121**. The evolution in this example uses the full matrix. The small subspace is a tool for bounding the solution.

## 1. A positive overlap with a small eigenvalue tail

Take a block of $b$ species with $r_j=1+\Delta[j/(b-1)-1/2]$, $0<\Delta<2$. Use the units and assumptions of [the rotating-channel study](../HDBLAST_MIXING_BOUND_20261215/rotation.md). Physical momenta, energies and rates below are divided by the field mass $m$. Time intervals are in units $1/m$. Put

$$
 h_j=\sqrt{p^2+\mu^2r_j^2},\quad h=\operatorname{diag}(h_j),\quad
 \gamma_j=\eta\mu^2r_j^2/h_j,\quad G=\sum_j\gamma_j,\quad v_j=\sqrt{\gamma_j/G}.
$$

With $\eta>0$, take a rectangular window of **full width** $\tau>0$, centered at zero. Its standard deviation is $\tau/\sqrt{12}$. The proposed collision matrix is

$$
 \Gamma_{ij}=\sqrt{\gamma_i\gamma_j}\,
 \operatorname{sinc}[(h_i-h_j)\tau/2],\qquad \operatorname{sinc}(x)=\sin(x)/x .
$$

The continuous value at zero is one. Write $W=h_{\max}-h_{\min}$, $c=(h_{\max}+h_{\min})/2$, $Z=\tau W/4$. With $t$ uniform on $[-1,1]$ and $\phi(t)=\exp[i(h-cI)\tau t/2]v$, we have $\Gamma=G\,\mathbb E\,\phi\phi^\dagger$. The Gram matrix is positive definite. A linear combination with zero squared integral vanishes on the interval by continuity. Its first $b$ Taylor coefficients at zero give a nonsingular Vandermonde system in the distinct energies. In the degenerate limit or at zero width the matrix becomes rank one.

Choose $1\le k<b$. Let $P$ project on the Krylov subspace spanned by $v,hv,\ldots,h^{k-1}v$, and $Q=I-P$. For decreasing eigenvalues $\lambda_j$ and $B_k=2^{1-k}/k!$,

$$
 \frac{\sum_{j>k}\lambda_j}{G}
 \le\frac{\operatorname{tr}(Q\Gamma)}{G}
 \le \frac{B_k^2 Z^{2k}}{2k+1}.
$$

The first inequality is the variational principle for the sum of the top $k$ eigenvalues. For the second, interpolate $e^{iZtu}$ in $u=2(h_j-c)/W$ on the $k$ Chebyshev roots in $[-1,1]$. The monic polynomial of the nodes has supremum $2^{1-k}$. The divided difference of order $k$ has magnitude at most $|Zt|^k/k!$, by its simplex integral of the derivative. This argument also applies to complex values and repeated nodes by continuity. The interpolant times $v$ belongs to the chosen subspace, so $\|Q\phi\|\le B_k|Zt|^k$. Average its square.

## 2. Leakage needs the cross term

Write $\|\cdot\|_*$ for the sum of singular values. By the triangle inequality for the average of rank-one matrices,

$$
 \frac{\|Q\Gamma P\|_*}{G}
 \le\frac{B_k Z^k}{k+1}.
$$

For **odd** $k$ we also have

$$
 \frac{\|Q\Gamma P\|_*}{G}
 \le\frac{(B_k+B_{k+1}) Z^{k+1}}{k+2}.
$$

Indeed, the centered average leaves only cosine times cosine and sine times sine. The degree-at-most-$k$ interpolant of the cosine at $k+1$ symmetric nodes is even, so its degree is at most $k-1$. The projected cosine error is thus bounded by $B_{k+1}|Zt|^{k+1}$. For sine the $k$-node bound suffices since the norm of the whole sine vector is at most $|Zt|$.

Use $C(F)=A-\{\Gamma,F\}/2$ with $0\preceq A\preceq\Gamma$ and $0\preceq F\preceq I$. This includes $A=f\Gamma$ for a common equilibrium fraction $0\le f\le1$. The two diagonal contributions to the projected gain and loss each lie between zero and $\operatorname{tr}(Q\Gamma)$. The off-diagonal block of $F$ has norm at most $1/2$ since $\|F-I/2\|\le1/2$. Hence

$$
 |\operatorname{tr}(QC(F))|
 \le\operatorname{tr}(Q\Gamma)+\tfrac12\|Q\Gamma P\|_* .
$$

In particular at $k=3$ the right side divided by $G$ is bounded by $Z^6/4032+3Z^4/640$. The leading power in this estimate is four even though the eigenvalue tail is of order at most six. Replacing the collision matrix by its three largest eigenvalues would require controlling the moving eigenvectors as well.

## 3. Motion of the comparison subspace

Between production jumps use $n=\log a$ and $p'=-p$. The rank of $QhP$ is at most one, since multiplication by $h$ raises polynomial degree by one. Its norm $\ell_k$ is the ratio of the norms of the monic orthogonal polynomials of degrees $k$ and $k-1$ on the energy grid with weights proportional to $\gamma_j$. Indeed the degree-$k$ term arises only from multiplying the last normalized polynomial by $h$. This gives $|\operatorname{tr}(Q[h,F])|\le\ell_k$ by the same off-diagonal Pauli bound.

For explicit constants set $h_0^{\rm ref}=\sqrt{p^2+\mu^2}$, $d=\mu^2\Delta/h_0^{\rm ref}$, $r_\pm=1\pm\Delta/2$ and $R=r_+/r_-$. Compare with the uniform grid $x_j=j/(b-1)-1/2$. Its analogue of $\ell_k$ is denoted by $\ell_k^{(0)}$. Then

$$
 \ell_k\le d\,\ell_k^{(0)}\,r_+ R^{k(k+1)}.
$$

To see this, use scaled nodes $(h_j-h_0^{\rm ref})/d$ and unnormalized weights $r_j^2 h_0^{\rm ref}/h_j$. The weights lie in $[r_-^2,r_+^2]$. Each scaled node spacing divided by its original spacing lies in $[r_-,r_+]$ by the mean value theorem applied to $h(r)$, since $r h_0^{\rm ref}/h(r)$ lies in that interval. The Gram determinant $D_l$ of the first $l$ monomials is a sum over subsets of $l$ nodes of the product of their weights times the squared Vandermonde determinant. Its ratio to the uniform determinant lies between $r_-^{l(l+1)}$ and $r_+^{l(l+1)}$. Use $D_0=1$ and $\ell_k^2/d^2=D_{k+1}D_{k-1}/D_k^2$, obtained by orthogonalization. For $k=3$ the script verifies $(\ell_3^{(0)})^2=9(b^2-9)/[140(b-1)^2]$ by rational orthogonalization for $b=53,54$.

There is also a gap-independent bound on the rotation. Take the normalized exterior product of the $k$ columns $h^j\sqrt\gamma$, $0\le j<k$, where the square root denotes a vector. Before normalization each coordinate indexed by a $k$-element subset $I$ is

$$
 L_I=\prod_{i\in I}\sqrt{\gamma_i}\prod_{i<j\in I}(h_j-h_i),\qquad
 (\log L_I)'=\frac{p^2}{2}\left(\sum_{i\in I}\frac1{h_i}\right)^2 .
$$

This uses $h_j'=-p^2/h_j$ with constant masses and width scale. The derivative norm of the normalized exterior product is the standard deviation of these logarithmic derivatives with weights proportional to $L_I^2$. It equals the Frobenius norm $\|QP'P\|_{\rm F}$. To verify this, differentiate the wedge of a real orthonormal frame. In-frame terms vanish by antisymmetry and normalization. Replacing different frame vectors by their perpendicular derivatives gives mutually orthogonal contributions.

The range of the logarithmic derivatives is at most $k^2/2$ times the range of $p^2/h_j^2$. The standard deviation is at most half the range. Also $\operatorname{rank}(QP'P)\le\min(2,k,b-k)$ since for $j\ge2$ the derivative of $h^j\sqrt\gamma$ is $(1/2-j)p^2h^{j-2}\sqrt\gamma$ inside the subspace. The nonzero eigenvalues of $Q'$ are the positive and negative singular values of $QP'P$. Combining the Pauli bound with the [redshift integral](../HDBLAST_MIXING_BOUND_20261215/rotation.md) gives, over any segment of a trajectory,

$$
 \int |\operatorname{tr}(Q'F)|\,dn
 \le\int \|QP'P\|_*\,dn
 \le\frac{\sqrt{\min(2,k,b-k)}\,k^2}{4}\log R .
$$

This is a change in the projected count. It has no direct interpretation as heat.

## 4. A finite expansion test

Keep the [original signed sweep, normalizations, empty start, common kinetic stress and Friedmann assumptions](../HDBLAST_MIXING_BOUND_20261215/README.md) with $N=160$, blocks $54,53,53$, $\mu=0.01$, $g=5.1\times10^{-7}$ and $q_i=20$. Assume a regular solution. Use $k=3$ in each block and the full matrix in the evolution. On the tracked shells $1\le y\le16$ between jumps assume

$$
 F'=\frac{-i[h,F]+K C(F)}{gq},\qquad
 0<\Delta\le10^{-4},\quad K\ge0,\quad K\eta\le2\Delta,\qquad
 0<\tau W\le1 .
$$

The scalar $K$ and window can depend on time, block and momentum. The conditions are upper bounds at each point. One example is $\Delta=\eta=10^{-4}$ and $K=1$ with $\tau\le10^6$, since $W\le\mu\Delta$. At the jump use the original map on all species. No momentum redistribution of the heavy states is included.

The previous estimates give $\ell_3<0.26d$ and a total integrated rotation below $0.00096$ per shell. Summing the three block traces gives $\sum G\le N\eta\mu^2 r_+^2/h_0^{\rm ref}$. For $Z\le1/4$ the sum of the three Hamiltonian bounds and absolute projected collision terms including $K$ is bounded by

$$
 d\left[3(0.26)+2Nr_+^2(Z^6/4032+3Z^4/640)\right]
 <\frac{3(0.525)}2 d .
$$

This replaces the earlier speed coefficient by $\rho=0.525$ with nine distinguished directions. The remaining count has fraction $f_*=151/160$ in the signed jump inequality. Here are the steps with conservative roundings.

1. Before each tracked crossing the incoming occupation fraction is bounded by $9/N+0.00096/N+3\rho\mu^2\Delta(16^2-1)/(2N\kappa g q_i)<0.06$. Use $d\le 2\mu^2\Delta a/(\kappa y)$ and $a/y\le1$ until crossing. The earlier field comparison now uses $1-2f_{\rm in}\ge0.88$. Starting from 400, the same 252 quarter steps in $a^{3/2}$ rounded upward give $J(16)<123$.
2. For $x=\min(a,16)$ define $B(a)=3x^5-5x^3+2+5(x^2-1)(a^3-x^3)$. Integrating the momentum bound over crossed shells gives a coefficient below $0.00436$ before $\Delta B$. With $q\ge58/a^2$ from 10 onward, an upper bound on cumulative loss through 121 is
   $0.00436\cdot10^{-4}[B(10)+(20/58)(B(121)-B(10))]+0.012<339.38$.
   The last term covers rotation using $\int_1^{16}dC\le 2(16^3-1)/(3N\cdot1.477)$.
3. For the projected count $U$ on tracked shells already crossed, the signed jump gives $U\ge 2f_*[J_i-J(x)]-339.38$. At 99% visibility $aJ+D\le0.01Y\le0.01aJ_i<4a$, so $J<4$ and $U<400$ by $D\ge a\mu U$. Before 16 this contradicts $J_i>399$ and the count bound. From 16 through 121 the count bound implies $U>181$.
4. A stronger necessary energy follows by packing momenta. Relax the projected occupation ceiling to all $N$ states and allow every $y\ge0$. For fixed $U$, the integral of $\kappa y/2$ against this count is smallest on a filled ball $0\le y\le y_0$, where $U=2\kappa^3 y_0^3/(3\beta)$. Subtract the ball profile times the same measure. The count difference integrates to zero and its product with $y-y_0$ is nonnegative pointwise. Since the true comoving energy is at least $\kappa y/2$,
   $D\ge(3/8)(3\beta/2)^{1/3}U^{4/3}>4(121)$
   for $U>181$, using $\beta>1.477$. This contradicts the required energy through 121.

Thus the stated model excludes the target throughout that interval. The improvement from the momentum floor could also be used in other models. Comparing the resulting integers alone cannot isolate the physical effect of resolving the decay channels.

## 5. Checks and interpretation

Run **python3 -I -B spectrum.py** with NumPy. The expansion inequalities use rational arithmetic. The numerical tests separately check 128 normalized matrices across both block sizes, four spreads, four momentum parameters including the infinite-momentum limit, and four values of $Z$. They compare the sinc kernel with direct time integration, test the two spectral bounds at ranks one through five, and compare the motion of a differentiated QR basis at two quadrature orders. At $b=53$ and $\Delta=10^{-4}$, the integrated rank-three rotation norm over the **whole redshift path** from infinite momentum to zero is about $3.87\times10^{-5}$ for this block.

For $b=53$, $\Delta=10^{-4}$, $p=0$ and $Z=1$ the normalized rates are

| $k$ | Eigenvalue tail | Projected trace | Cross norm |
|---:|---:|---:|---:|
| 1 | 0.10408 | 0.10629 | 0.04444 |
| 2 | 0.002109 | 0.004400 | 0.04723 |
| 3 | 0.00001619 | 0.00009370 | 0.003375 |

This sample illustrates the spectral estimates outside the narrower window range of the expansion example. Full rank follows analytically. Eigenvalues below floating-point resolution cannot be certified by the matrix tests.

The rectangular law postulates an overlap in the **local collision rate**. A detector that bins outgoing particles after the event does not by itself modify that rate. In a coarse-graining derivation, the same free phases can already occur in an interaction-picture average. For example a coherent rate rotated by the free Hamiltonian and averaged once gives precisely this sinc factor. Averaging that rate again over the same free rotation can introduce a second factor. Keep the Hamiltonian once in the chosen picture and derive the dissipator and any dispersive correction in that picture. Treating the overlap as independent microscopic distinguishability requires additional information about the bath and decay products. A controlled local approximation would also need a window long compared with bath memory and short compared with changes in momenta, populations and rates. Neither the window nor those scale separations are established here. This test supplies no measured plasma temperature or evidence for a higher-dimensional origin.
