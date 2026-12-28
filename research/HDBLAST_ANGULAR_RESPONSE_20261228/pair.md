# An exact two-pattern sector in the original 64 components

[Integer polynomial certificate](pair.py) · [Linear angular modes](angular.md)

A generic angular perturbation changes the shape of the stress at second order. One particular degree-five mode admits an exact reduction at finite amplitude. The original degree-seven map $N$ and a new map $X$ take values in the **same** real 64-dimensional target. On the unit three-sphere they satisfy
$$
 |N|^2=|X|^2=1,\quad \Delta N=-63N,\quad \Delta X=-35X,\quad
 \nabla_a N\cdot\nabla_b N=21\gamma_{ab},\quad
 \nabla_a X\cdot\nabla_b X=\tfrac{35}3\gamma_{ab}.
$$
All cross products of $N$ or any of its first derivatives with $X$ or any of its first derivatives vanish pointwise. The target needs no additional field components. What follows is a finite polynomial certificate, independent of numerical evolution.

## The maps

Put $x=(z,w)\in\mathbb C^2$, $a=z,b=w,c=-\bar w,d=\bar z$ and $h=ad-bc=|x|^2$. For degree $p$ define
$$
 P_{p,i,j}=[t^i] (a+ct)^{p-j}(b+dt)^j,\qquad C_i=\binom7i.
$$
Take indices from zero. Define the following eight-by-six integer matrices
$$
 A=\begin{pmatrix}
 0&0&0&0&7&0\\
 7&0&0&0&0&-49\\
 0&-21&0&0&0&0\\
 0&0&35&0&0&0\\
 0&0&0&-35&0&0\\
 0&0&0&0&21&0\\
 -49&0&0&0&0&-7\\
 0&7&0&0&0&0
 \end{pmatrix},\quad
 B=\begin{pmatrix}
 0&-2&0&0&0&0\\
 0&0&-2&0&0&0\\
 0&0&0&6&0&0\\
 -4&0&0&0&10&0\\
 0&-10&0&0&0&4\\
 0&0&-6&0&0&0\\
 0&0&0&2&0&0\\
 0&0&0&0&2&0
 \end{pmatrix}.
$$
The desired eight-by-eight matrices are
$$
 N_{ij}=\frac{C_j P_{7,i,j}}{\sqrt{8C_i C_j}},\qquad
 X_{ij}=\frac{\sum_{m,n=0}^5 A_{im}P_{5,m,n} B_{jn}}{\sqrt{1440 C_i C_j}}.
$$
Both obey $\overline{M_{ij}}=(-1)^{i+j} M_{7-i,7-j}$. This real subspace has 32 independent complex entries with inner product $\operatorname{Re}\operatorname{tr}(M^\dagger M')$. Taking $\sqrt2$ times the real and imaginary parts of the first four rows identifies it isometrically with $\mathbb R^{64}$.

On $h=1$, $\sqrt8 N$ is the seventh symmetric power of the fundamental matrix $\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ in the normalized symmetric basis. Haar probability is uniform measure on the three-sphere. By orthogonality of unitary irreducible matrix coefficients,
$\int N_{ij}\overline{N_{kl}}=\delta_{ik}\delta_{jl}/64$.
In the real form the 64 components therefore constitute a complete degree-seven harmonic basis divided by eight, up to a fixed orthogonal change of coordinates.

## Direct verification

Run **python3 -IB pair.py**. Every check uses equality of integer polynomial coefficients, with $a,b,c,d$ treated as formal independent variables. Conjugation on the real section interchanges $a,d$ and sends $b,c$ to $-c,-b$. The Euclidean Laplacian is $4(\partial_a\partial_d-\partial_b\partial_c)$. The script checks reality, homogeneity and harmonicity of every entry. Restricting a homogeneous degree-$p$ harmonic to the unit three-sphere gives eigenvalue $-p(p+2)$.

For contractions the script uses the complex-linear extension of the real inner product,
$$
 M\cdot M'=\sum_{ij}(-1)^{i+j} M_{7-i,7-j} M'_{ij}.
$$
This formula works for formal partial derivatives too. Because $C_i=C_{7-i}$ and $C_i$ divides 105, all square roots and denominators in the products cancel after clearing common factors. For $M=N,X$ let $p=7,5$ respectively, $\lambda=p(p+2)$, and take $i,j$ below to be coordinate indices. The checked identities are
$$
 M\cdot M=h^p,\qquad
 12\partial_i M\cdot\partial_j M=
 2\lambda h^{p-1}\partial_i\partial_j h+
 (3p^2-\lambda) h^{p-2}\partial_i h\partial_j h .
$$
On tangent vectors at $h=1$ the last term drops out and the Hessian of $h$ is twice the metric. The script separately verifies all 25 mixed products, including the undifferentiated maps. This proves the required pointwise identities.

## Why the nonlinear equations close

Take the material direction $M=\cos\alpha\,N+\sin\alpha\,X$ and the two bulk fields $\Phi_i=\psi_i N+f_i X$, with $\alpha$ uniform on the shell and the bulk coefficients functions of time and radius. The unit constraint is automatic. The material gradient is isotropic with eigenvalue average $63\cos^2\alpha+35\sin^2\alpha$. Its angular momentum flux vanishes because $N,X$ are orthogonal to both angular derivatives. Every pairwise inner product in the surface potential is uniform. The force is a linear combination of $N,X$ with angle-independent coefficients. Projection onto the unit sphere in the target leaves only the direction $-\sin\alpha\,N+\cos\alpha\,X$ in that plane. The angular Laplacian preserves the plane of patterns as well.

The scalar stress has the sum of the two radial kinetic terms and the angular term $63|\psi|^2+35|f|^2$, with no mixed terms. The gravitational metric and junctions can remain spherical, but the mass, energy, motion and flux must be evolved with the new terms. The componentwise receiving boundary preserves the same form. This gives a consistent symmetry reduction for the stipulated model. A solution in this sector need not be stable against other angular perturbations.
