# An exact second angular pattern in 64 components

**Computer-assisted existence proof.** On the unit three-sphere let $\widehat Y_d$ be a complete column of real degree-$d$ scalar harmonics, orthonormal for uniform probability measure, divided by $d+1$. The addition theorem and isotropy imply
$$
 |\widehat Y_d|^2=1,\qquad \nabla_a\widehat Y_d\cdot\nabla_b\widehat Y_d=\frac{d(d+2)}3\gamma_{ab}.
$$
Put $N=\widehat Y_7$. There exists a real matrix $A$ of size $64\times25$ such that $X=A\widehat Y_4$ satisfies the **pointwise** conditions
$$
 |X|^2=1,\quad \nabla_a X\cdot\nabla_b X=8\gamma_{ab},\quad
 X\cdot N=X\cdot\nabla_aN=X\cdot\nabla_a\nabla_bN=0.
$$
In particular $N\cdot\nabla_a X=0$ and $\nabla_a N\cdot\nabla_b X=0$ by differentiation. Also $\Delta X=-24X$. An orthogonal change of the original 64-component basis simply rotates both patterns.

This permits finite mixing in the original material. For example, if the surface direction is $n=N\cos\beta+X\sin\beta$, it is a unit vector everywhere and its angular gradient tensor is $(63\cos^2\beta+24\sin^2\beta)\gamma/3$. A bulk field $\Phi_i=\psi_iN+Z_iX$ with radial coefficients has spherical stress, including vanishing mixed angular flux. The scalar contractions in the local potential are angle independent. Its vector derivatives stay in the span of $N,X$, as do the Laplacian and the tangent projection for $n$. The reduced dynamics therefore close at finite angle for a componentwise identical linear wall law. Existence of the angular patterns makes no claim about nonlinear stability or how to prepare them in nature.

## Why there are only 325 scalar equations to check

The isometry double cover of the three-sphere is $SU(2)_L\times SU(2)_R$. Its degree-$d$ real harmonic space complexifies to spin pair $(d/2,d/2)$, as follows by identifying the sphere with $SU(2)$ and taking matrix elements of spin $d/2$. The two factors act by left and right multiplication, with the dual of the second spin identified with that spin. At a chosen base point the stabilizer is the diagonal $SU(2)$.

For a real coefficient matrix linking two harmonic columns, products involving at most two covariant derivatives define equivariant maps to fields of tensor rank at most two. At the base point, evaluation intertwines the diagonal subgroup with tensors made from spin one. Only spins zero through two can occur. A spin pair $(p,q)$ with $|p-q|>2$ restricts to spins from $|p-q|$ through $p+q$, so all those evaluations vanish. Transitivity gives vanishing everywhere. This argument includes two derivatives on one factor or one derivative on each.

We label irreducible pairs below by **dimensions** $(2p+1,2q+1)$. For $A$ choose the six blocks
$$
 (4,10),\ (4,12),\ (6,12),\ (10,4),\ (12,4),\ (12,6).
$$
They come from coupling spins $7/2$ and $2$ in each factor. The total real dimension is 320. Every such matrix satisfies the three mixed identities with $N$. For a symmetric $25\times25$ matrix $E$, couple spins $2,2$ and take only the two blocks $(1,9),(9,1)$. Both have positive interchange parity, since $(-1)^{4-p}(-1)^{4-q}=1$. These 18 directions give $\widehat Y_4^t E \widehat Y_4=0$ and $(\nabla_a \widehat Y_4)^t E \nabla_b \widehat Y_4=0$ everywhere. It now suffices to solve
$$
 F(x)=\operatorname{upper}\big(A(x)^tA(x)-I_{25}-E(x)\big)=0,
 \qquad x\in\mathbb R^{338},\quad F\in\mathbb R^{325}.
$$
Here upper keeps the upper triangle including its diagonal. The first 320 coefficients give $A$ and the last 18 give $E$. The condition is weaker than demanding $A^t A=I$. That extra restriction would discard useful directions.

## Coordinates for the certificate

[compatible.py](compatible.py) implements the following conventions. Couple each pair of spins in the usual real Condon–Shortley Clebsch–Gordan convention, in order of increasing weight. For dimensions $n,m,k$ and indices $i,j,t$ starting at zero set $h=(n+m-k-1)/2$, $t=i+j-h$. The coefficient is
$$
 \sqrt{\frac{k\,h!(n-1-h)!(m-1-h)!}{(n+m-1-h)!}
 i!(n-1-i)!j!(m-1-j)!t!(k-1-t)!}
 \sum_z\frac{(-1)^z}{z!(h-z)!(n-1-i-z)!(j-z)!(i-h+z)!(m-1-j-h+z)!}.
$$
Terms with inadmissible factorials are omitted. The two couplings are taken in the left and right indices separately.

To fix a real basis on a pair of dimensions $(n,m)$ of equal parity, let $r=im+j$, $r'=nm-1-r$, $s=(-1)^{i+j}$. For each $r<r'$ in ascending order use
$$
 (e_r+s e_{r'})/\sqrt2,\qquad
 \mathrm i(e_r-s e_{r'})/\sqrt2.
$$
At a central index use $e_r$ if $s=1$ and $\mathrm i e_r$ otherwise. These are fixed by the product spin conjugation and orthonormal. Denote this matrix of columns by $U_{n,m}$. For output block dimensions $(k,l)$, expand each column of $U_{k,l}$ by the two couplings, regroup the indices into the two harmonic spaces and apply $U_{n,n}^*\otimes U_{m,m}^*$, with star denoting conjugate transpose. Standard reflection symmetry of the Clebsch–Gordan coefficients makes the result real. We use the real Euclidean identification of a vector with its dual. In particular the maps taking the two sets of coordinates into matrices are Frobenius isometries, by orthogonality of the spin blocks.

## Exact bounds and a nearby root

Run the following from the folder containing [coefficients.txt](coefficients.txt).

    OPENBLAS_NUM_THREADS=1 python3 -IB compatible.py

The displayed decimals in that file specify a rational centre $x_0$ of norm below six. They came from a minimum-norm Newton search with backtracking. The proof needs only this centre. NumPy proposes a right inverse. Every bound used to accept it is checked with integers or rational arithmetic.

* Each real basis entry sums at most eight signed square roots of rationals. The script truncates each contribution toward zero on a $2^{-64}$ grid by integer square roots. Both coefficient maps therefore have operator error below $\delta=1024\cdot8\cdot 2^{-64}<10^{-14}$ from the Frobenius bound on the entire array. Each array has fewer than $1024^2$ entries.
* With these truncated maps the full Gram residual has Frobenius norm below $10^{-11}$. The exact maps add at most $(12+6\delta)6\delta+6\delta$, hence $\|F(x_0)\|<10^{-10}$. Taking the upper triangle cannot increase the norm. Differentiation of the Gram product gives derivative error at most $2[6\delta+(6+6\delta)\delta]+\delta<10^{-12}$.
* Write $J=F'(x_0)$. Round the approximate derivative down entrywise to a $2^{-24}$ grid, giving $J_q$. Then $\|J-J_q\|\le 332\cdot 2^{-24}+10^{-12}$. A matrix $B$ on a $2^{-20}$ grid passes $\|B\|_F<1000$ and $\|I-J_qB\|_F<1/4$. These two integer tests imply $\|I-JB\|<1/2$. Thus $R=B(JB)^{-1}$ is an exact right inverse of norm below 2000.
* The quadratic remainder is $Q(v)=\operatorname{upper}(A(v)^tA(v))$. On the ball of radius $r=10^{-6}$, it has norm at most $r^2$ and Lipschitz constant at most $2r$. The map $v\mapsto-R(F(x_0)+Q(v))$ sends that ball into itself since $2000(10^{-10}+r^2)<r$, and contracts by at most $4000r$. Its fixed point satisfies $F(x_0+v)=0$.

Consequently an exact solution exists within the reported ball. The derivative there still has full row rank since $2r\|R\|<1$, giving a local 13-dimensional solution set before accounting for symmetries. The decimal centre by itself is approximate. The reduced radial equations use only the exact identities, so there is no need to approximate the angular map during time evolution.

## Independent diagnostics

Run the optional [sample check](sample_patterns.py) with NumPy, SciPy and SymPy.

    OPENBLAS_NUM_THREADS=1 python3 -IB sample_patterns.py

This check recomputes the 338 directions by SymPy spin coupling, compares the bases and builds the harmonic maps from matrix exponentials of the spin generators. Along geodesics, the first derivative applies a generator and the second derivative applies its square. Polarizing gives the symmetric Hessian. At the supplied centre the largest sampled norm error across 65 points was below $10^{-11}$. Sampling diagnoses convention and implementation mistakes. The contraction argument above establishes existence.
