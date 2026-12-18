# What could distinguish two ways for a pair to move?

[Main results](README.md) · [Exact checks](contacts.py) · [Cubic contact measure](cubic.md)

## Why a single contact is insufficient

The four numerical cases distinguish specific Hamiltonians. They cannot measure the number of spatial dimensions. To see the obstruction, let $T$ be the free pair kinetic operator and $u$ the site where a pair is created and destroyed. The prepared donor only reaches the closed span of $p(T)u$ for polynomials $p$. The spectral theorem identifies this space with $L^2(\mu)$ where $\mu(B)=\langle u,1_B(T)u\rangle$. Here $u$ becomes the constant one. Orthogonalizing powers gives a tridiagonal Jacobi chain with $u$ at the first site. The band is compact, so polynomials are dense. In the present cubic example the measure has infinite support.

Apply this unitary change independently to each donor and leave the prepared, source and environment states fixed. It maps the **entire coupled Hamiltonian on the accessible space**, including all returns, to one with two half-lines and generally nonconstant bonds. It preserves conversion probabilities, kinetic-energy statistics and source scattering. The cubic and uniform half-line models in the [table](README.md) have different endpoint measures. The exact equivalent chain has the cubic measure. Observing spatial orientation would require extra operators.

## A proposed two-contact experiment

Change the problem. Couple coherent probes to two sites $u,v$ on the **same** free cubic pair lattice, at the origin and one nearest neighbor. The two donors used for the production tables have separate lattices. Their joint production data do not measure this proposed response.

Let $A$ be cubic adjacency and $Z=A/6=1-T/(6J)$. Write $z$ for its spectral variable and $\nu$ for its distribution at $u$. The two by two spectral measure has density relative to $\nu$

$$
 \frac{dM}{d\nu}(z)=
 \begin{pmatrix}1&z\\ z&1\end{pmatrix}.
$$

Translation symmetry gives equal diagonals. The average of the six neighbor vectors is $Zu$, and all six have equal mixed spectral measures with the origin by cubic symmetry. This gives the off-diagonal. The determinant $1-z^2$ is positive in the band interior. A scalar Jacobi chain with a cyclic endpoint has rank at most one at each spectral value for any two probes. The distinction requires phase information. For example, differences of spectral weights of $u+v$ and $u-v$ divided by four give the real cross term. Probes $u\pm i v$ recover the other quadrature with the corresponding sign convention.

**A caution about finite resolution.** A single-channel model with an unrestricted second probe can exactly reproduce the two-by-two **bin integrals** for any fixed finite family of energy bins. Refine the bins and their complement to disjoint sets $B$. Realize $u=1$ in $L^2(\nu)$. On each set let $v=+1$ on a subset of mass $\int_B(1+z)d\nu/2$ and $v=-1$ elsewhere. Such subsets exist since the free cubic measure has no atoms. The level sets of its nonconstant analytic dispersion have zero volume. Both diagonals and the mixed entry now integrate correctly. This construction does not in general reproduce phase histories, nonlinear scattering data or all possible bin refinements with the same probe.

## A test with a bounded second contact

Suppose instead that $v$ must lie within the first $K$ sites of a scalar Jacobi chain with nonzero successive bonds, with $u$ its first site. The span $\mathcal V_K$ of $u,Zu,\ldots,Z^{K-1}u$ then contains $v$. This is a testable restriction on the proposed alternative. For $0\le i,j<K$ put

$$
 H_{ij}=\langle u,Z^{i+j}u\rangle,\qquad
 x_i=\langle u,Z^i v\rangle,\qquad
 D_K=\|v\|^2-x^\dagger H^{-1}x .
$$

Here $H$ is a Gram matrix, invertible when $u$ sees at least $K$ distinct spectral points. Least squares gives $D_K=\|(1-P_{\mathcal V_K})v\|^2$. It must vanish for the constrained chain. For the cubic neighbor the projection is **exactly $Zu$** at every $K\ge2$. Indeed the cross term above makes $v-Zu$ orthogonal to every polynomial vector and $\|Zu\|^2=6/36$. Consequently

$$
 D_K=5/6 \quad(K\ge2).
$$

Already $K=2$ uses only moments of orders zero through two. In the dimensionless normalization above $H=\operatorname{diag}(1,1/6)$ and $x=(0,1/6)^T$. If every measured matrix and vector entry and $\|v\|^2$ differ by at most $e=0.01$ in absolute value from these targets, the smallest eigenvalue of the Hermitian matrix is at least $1/6-2e$. Thus

$$
 D_2\ge1-e-\frac{e^2+(1/6+e)^2}{1/6-2e}>0.77.
$$

This is a deterministic tolerance conditional on those errors. It assumes the energy scale and the primitive moments are calibrated. It does not supply a likelihood for actual detectors. [contacts.py](contacts.py) counts cubic paths directly with rational weights, checks mixed moments up to order 14 and repeats the projection test through $K=8$. A source coupled to the **symmetric normalized sum of the six neighbors** instead gives $\sqrt6 Zu$ and zero residual already at $K=2$. Which contact is resolved matters.

There is also a bin test. If $\nu$ is fixed, a second probe in the first $K$ sites has representative $p(z)$ of degree at most $K-1$. For $K\ge2$, matching the mixed term on $K$ disjoint intervals of positive mass would require $\int_B(p-z)d\nu=0$ in each. Each nonzero real or imaginary polynomial part of the difference would need at least $K$ distinct roots by continuity and absence of atoms. Thus $p=z$, contradicting the second diagonal. The unrestricted bin example evades the degree restriction.

**Interpretation.** A nonzero residual rejects a specified scalar chain with specified contact support. Extra internal channels or nonlocal couplings can generate the same effect. Neither this result nor a rank-two spectrum selects extra spacetime dimensions. The immediate next calculation is to replace the independent pair coordinates by a common field with a specified exchange symmetry, match its local spectra to a control and compute what cross terms a source can actually recover.

## Relation to existing work

* [Guttmann, Lattice Green functions in all dimensions](https://arxiv.org/abs/1004.1435) gives background for lattice returns. [Yafaev](https://arxiv.org/abs/2205.13204) and [Kazinski and Korolev](https://arxiv.org/abs/2307.00473) discuss scattering theory and multichannel thresholds. [Danielyan](https://arxiv.org/abs/1608.01773) discusses boundary uniqueness. The [production proof](production.md) specifies the nontangential version it uses.
* [Jacob et al.](https://arxiv.org/abs/2108.13369) examine when a scattering particle can act as a work source. This study reports kinetic energy exchange. It makes no thermodynamic work assignment.
* [Cuntín et al.](https://arxiv.org/abs/2608.11316) study occupation statistics, pressure and recurrence in small interacting quantum lattices. These provide examples of tests beyond production. [Mukaida and Yamada](https://arxiv.org/abs/2402.14054) and [Mukaida and Tsuji](https://arxiv.org/abs/2609.01480) treat delayed thermalization, splitting and scattering in specified reheating scenarios. Their rates and gravitational-wave predictions do not carry over to this model.
* The [HDblast program](https://doi.org/10.5281/zenodo.17088132) has previously considered four-dimensional replicas of prescribed linear responses. The single-contact argument here concerns a specific lattice Hamiltonian. Any application to a cosmological history would additionally need a dynamical source, expansion, a collision model with inverse processes, particle statistics, and checks of pressure, occupation and duration of equilibration.
