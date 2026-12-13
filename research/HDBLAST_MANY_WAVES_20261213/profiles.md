# Counting modes and controlling their local amplitude

Use the round unit three-sphere with volume divided by $2\pi^2$, real one-forms identified with vectors by the metric, and $C=*d$. Let $\mathcal P(z)$ have as columns any volume-orthonormal list of profiles. Then $\langle\mathcal P^\top\mathcal P\rangle=I$. The norm of $\mathcal P(z)$ below is the Euclidean operator norm. It controls the field at one location for **all** coefficient vectors, including those that interfere constructively there.

## The earlier profiles in a larger family

In the [earlier orientation](https://github.com/maldonado-research/HDblast/blob/00136e4b337048777cc1533c2424f543475463ed/research/HDBLAST_TWO_WAVES_20261213/spatial.md) write
$$
 \xi=\operatorname{Im}\sum_i\bar z_i\,dz_i,\qquad
 \theta=z_1dz_2-z_2dz_1,\qquad V(P)=\operatorname{Re}(P\theta).
$$
The rows $(\bar z_1,\bar z_2),(-z_2,z_1)$ form a unitary matrix taking tangent differentials to $i\xi,\theta$. Thus $(\xi,\operatorname{Re}\theta,\operatorname{Im}\theta)$ is an oriented orthonormal coframe. Direct differentiation gives $d\theta=2i\xi\wedge\theta$ and $*(i\xi\wedge\theta)=\theta$. A holomorphic polynomial homogeneous of degree $j$ has $dP=ijP\xi+Q\theta$ by Euler's identity. Hence
$$
 CV(P)=(j+2)V(P),\quad V(P)\cdot V(Q)=\operatorname{Re}(P\bar Q).
$$

Put $z_1=\sqrt t\,e^{i\phi_1}$ and $z_2=\sqrt{1-t}\,e^{i\phi_2}$. The metric has diagonal entries $1/[4t(1-t)],t,1-t$, so normalized volume is $dt\,d\phi_1\,d\phi_2/(2\pi)^2$.

* For $3\le n\le12$ take $P_n=\sqrt{n-1}\,z_1^{n-2}$. The $V(P_n)$ have unit mean squared length and are orthogonal by phase integration. They include the original 3 and 12 with coincident maxima. The operator norm squared is at most $\sum(n-1)=65$, attained at $z_1=1$. Replacing just $P_3$ by $\sqrt2 z_2$ includes the separated placement while preserving orthogonality and the upper bound. In the first family the relative phases are multiples of a **single** angle. Treating all relative phases as independent would change the model.
* At each $j=n-2$ use all monomials $P_{ab}=\sqrt{(j+1)!/(a!b!)}\,z_1^az_2^b$ with $a+b=j$, and their multiples by $i$. They give $2(n-1)$ real orthonormal profiles. This follows from independent phase integration, pointwise orthogonality of the two quadratures, and $\int_0^1 t^a(1-t)^b\,dt=a!b!/(j+1)!$. Each pair contributes $|P_{ab}|^2$ times the projector onto the plane of $\theta$ to $\mathcal P\mathcal P^\top$. The binomial identity sums these weights to $n-1$. Thus the 130 real profiles from 3 to 12 have operator norm squared exactly 65 everywhere, despite the increased count. An orientation-reversing isometry pulls a positive family back to a negative one.

## Full real curl eigenspaces

Write $X_i$ for the frame dual to the coframe above. The coframe derivatives are twice the cyclic wedge products, giving $[X_i,X_j]=-2\varepsilon_{ijk}X_k$. Each $X_i$ is Killing because these brackets are skew in the output and second index. With $\Delta=\sum_i X_i^2$ the scalar Laplacian acting componentwise, one obtains
$$
 Cu=2u+Tu,\qquad (Tu)_i=\varepsilon_{ijk}X_j u_k,\qquad
 C^2u=2Cu-\Delta u+\nabla\operatorname{div}u .
$$
Indeed $(T^2u)_i=X_jX_i u_j-\Delta u_i$ with summation over $j$, and commuting the first two derivatives contributes $-2Tu$. The scalar Laplacian commutes with every $X_i$. Curl is self-adjoint on smooth forms under the volume pairing by integration by parts.

Scalar harmonics of degree $\ell$ have eigenvalue $-\ell(\ell+2)$ and real dimension $d=(\ell+1)^2$. The radial Laplace formula gives the eigenvalue, and subtracting the dimension of polynomials of degree $\ell-2$ from that of degree $\ell$ in four variables gives the dimension. Restrictions of polynomials span a dense subspace and decompose into these harmonics.

For $\ell>0$ the vector coefficient space in this degree has dimension $3d$. The gradients of the scalar harmonics in that degree span $d$ dimensions. Their orthogonal complement in that space is divergence-free since divergence also preserves degree. The identity above restricts curl there to the two eigenvalues $\ell+2,-\ell$. Their multiplicities satisfy
$$
 m_++m_-=2d,\qquad (\ell+2)m_+-\ell m_-=6d,
$$
because $T$ has zero diagonal blocks and gradients have zero curl. Thus $m_+=(\ell+1)(\ell+3)$ and $m_-=(\ell+1)(\ell-1)$. For $\ell=0$ the three constant coefficients have eigenvalue 2. Each signed eigenvalue with $|n|\ge2$ therefore has real multiplicity $n^2-1$.

For a union of complete eigenspaces of total dimension $D$, a change of orthonormal basis preserves $\mathcal P\mathcal P^\top$. The rotations fixing a point act as all proper rotations of its tangent space. Since proper isometries preserve curl, the matrix there is scalar. Transitivity makes this scalar constant, and integrating the trace gives
$$
 \mathcal P(z)\mathcal P(z)^\top=(D/3)I_3 .
$$
Every orthonormal subfamily has operator norm at most $\sqrt{D/3}$ by orthogonal projection. In particular $\sum_{n=3}^{12}(n^2-1)=635$, so the complete positive band has norm $\sqrt{635/3}<14.55$. Adding the negative band doubles the dimension. This geometric identity alone gives no growth or energy estimate for mixed signs.

All these statements concern a finite set of wave profiles. Orthogonality fixes the mean square. It cannot make a nonlinear current stay in the selected span, enforce local charge transport, or imply coherent spatial alignment for every choice of profiles.
