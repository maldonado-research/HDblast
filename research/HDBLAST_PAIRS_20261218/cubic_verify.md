# Independent check with a cubic relative lattice

[Calculation](cubic_verify.py) · [Probability currents](cubic_verify.csv) · [Kinetic moments](cubic_energy.csv)

The source still moves on a line. Each converted pair now has an independent relative coordinate in $\mathbb Z^3$. The two conversion regions have length $L=9.7$ and gaps $d=0,0.25,1,5$. This check keeps the incident state, donor surplus $\delta=1/8$, conversion strength one and environment of Ricardo Maldonado's HDblast two-mobile-donor calculation. The incident source has energy 5, both donors are unconverted and each environment is in its ground state. The packet calculation averages over the uniform incident energy density on $[4.999,5.001]$.

At the same band width $0.32$ as a half-line pair with $J=0.08$, the cubic pair has $J=0.08/3$. At the same bond hopping $J=0.08$, its band has width $0.96$. A half-line control at $J=0.24$ matches this larger width. The two geometries at a given width also have the same mean energy in the conversion vector. Their variances in that vector differ. The values are $6J_{\rm cubic}^2$ and $J_{\rm line}^2$, respectively, so the cubic variance is two thirds of the half-line variance at matched width.

## Constructing the relative-coordinate measure

Write $A$ for adjacency to the six nearest neighbors and $K=J(6I-A)$. Conversion connects the donor only to $|0\rangle$, the relative origin. Its cyclic subspace under $K$ contains all daughter vectors accessible from the incident donor. The orthogonal complement is invariant and has no source. In Fourier coordinates the origin has uniform probability measure on the Brillouin zone and the kinetic energy is $2J\sum_{i=1}^{3}(1-\cos k_i)$.

The code starts at the origin in a cube of side $2n-1$. It takes $n-1$ Lanczos steps with adjacency. Every intermediate vector stays inside the cube, since a step moves one bond. Bipartiteness forces the diagonal coefficients to vanish. If $\beta_i$ are the resulting positive bonds, the dimensionless kinetic tridiagonal has diagonal 6 and off-diagonal $-\beta_i$. Its last diagonal is changed to $\beta_{n-1}^2/p_{n-1}$ where $p_1=6$ and $p_{i+1}=6-\beta_i^2/p_i$. This pins a zero eigenvalue by making the last Schur complement vanish. The resulting Gauss–Radau weights are the squared first components of its normalized eigenvectors.

A return path sampling the modified diagonal has length at least $2n-1$. Consequently the rule integrates every polynomial through degree $2n-2$ exactly before roundoff. For every degree $m$ through $2n-2$, the code checks the quadrature for $(A/6)^m$ against the simple random walk return probability. This vanishes at odd $m$. At $m=2r$ it is

$$
6^{-2r}\binom{2r}{r}\sum_{i+j+k=r}\binom{r}{i,j,k}^2 .
$$

This count follows by equating positive and negative step counts on each axis. The half-line control uses diagonal 2, bonds $-1$ and last diagonal $(n-1)/n$ before scaling by $J$. Its even return counts are Catalan numbers. In both cases the zero-energy quadrature node represents part of the continuum at finite resolution.

## Boundary matching and currents

The environment has $s$ real sites, unit bonds and diagonal $(1/8,65/8,\ldots,65/8,8)$. This termination preserves the zero-energy vector proportional to $(-1/8)^j$. In the environment eigenbasis let $R$ be the reflection about the endpoint vector. Combine the environment energies with the donor level 0 and pair levels $\epsilon_a-\delta$ to form $f$. The active matrix $\operatorname{diag}(f)+R\otimes X$ has eigenvalues $g$ and orthogonal eigenvectors $U$, with $X$ connecting the donor to the vector of square roots of the relative weights.

For spectator energy $f_j$ let $k=\sqrt{20(E-f_j-f)}$ with positive real or positive imaginary roots, and set $a=-ik$. For each interior level let $z=20(g+f_j-E)$ and $q=\sqrt{|z|}$. The diagonal and cross-face entries of the outward normal derivative map are $D$ and $-C$. For $z>0$ use $D=q\coth(qL)$ and $C=q/\sinh(qL)$. For $z<0$ use $D=q\cot(qL)$ and $C=q/\sin(qL)$. These expressions come from interpolating the two boundary values by hyperbolic sines or sines. The script checks that the sampled points avoid thresholds and poles of this representation.

For unit columns entering the near face the two boundary values $u,v$ obey

$$
M u-N v=2\operatorname{diag}(a),\qquad M v-N u=0,
$$

where $M=\operatorname{diag}(a)+U\operatorname{diag}(D)U^T$ and $N=U\operatorname{diag}(C)U^T$. Schur elimination gives the reflection block $u-I$ and transmission block $v$. For an excited spectator all modes are evanescent on the tested grids. Those blocks use real positive definite solves. For open spectators the weighted flux identity is tested on all open input columns.

The gap computation keeps propagating and evanescent states. With $G=\exp(ikd)$ on each free channel and $e$ the incident column, GMRES solves for the two returning and arriving amplitudes without spatial parity reduction,

$$
x-G r_B y=0,\qquad y-G r_A x=G t_A e.
$$

The left and right outgoing columns are $r_A e+t_A x$ and $t_B y$. Each open component contributes $(k_{ab}/k_{00})|\psi_{ab}|^2$. Entries on each side are ordered as neither, A only, B only and both. For a vector $p$ of four such currents in the desired sample, the reported ratio is $p_{AB}\sum p/[(p_A+p_{AB})(p_B+p_{AB})]$. The packet averages currents first, then computes this ratio. Columns `ratio`, `ratio_R` and `ratio_T` denote the combined, reflected and transmitted samples, respectively.

The kinetic check weights each current by the pair's kinetic energy $\epsilon$, measured up from its band minimum. The unconverted state contributes zero. Columns `RKA` and `RKB` include all reflected events with the relevant pair. Columns `RKAB_A` and `RKAB_B` include only joint conversion events. The four columns starting with `T` for kinetic moments follow the same convention. The last four columns sum over directions and give the means conditional on the indicated pair being present or on both being present. The code checks that the mean outgoing source energy plus both kinetic moments minus $\delta$ times the expected number of converted donors equals the incident energy to within $10^{-10}$.

## What changed with the relative-coordinate measure

At the four sampled gaps the direction-conditioned ratio for reflected events is below one for both narrow bands and above one for both wide bands. The ratio for transmitted events exceeds one in all four models. The table gives the ranges over the four gaps at $E=5$. The original narrow half-line row uses the stationary kinetic check. The other rows use the last stationary grid.

| Geometry | $J$ | Joint probability | Ratio given reflection | Ratio given transmission |
|---|---:|---:|---:|---:|
| Half-line | 0.08 | 0.001255–0.001377 | 0.095–0.112 | 1.514–1.660 |
| Cubic | 0.08/3 | 0.000661–0.000765 | 0.067–0.082 | 1.650–1.922 |
| Half-line | 0.24 | 0.326059–0.326703 | 1.042–1.500 | 1.272–1.277 |
| Cubic | 0.08 | 0.219669–0.220478 | 1.070–1.663 | 1.487–1.496 |

The narrow cubic sequence uses $(s,n)=(8,6),(12,10),(16,14),(20,16),(24,18)$. Its final change across the 32 currents was at most $5.50\times 10^{-12}$. For each wide band the calculation first increases $n$ at fixed $s=10$ through $20,26,32$. The last relative-node change was at most $1.76\times10^{-10}$ for cubic and $3.96\times10^{-10}$ for the half-line. Then $n=32$ stays fixed while $s$ increases through $12,14,16$. The last environment change was at most $2.29\times10^{-11}$ for cubic and $2.54\times10^{-11}$ for the half-line.

The packet uses $(s,n)=(16,14)$ for the narrow cubic band and $(12,28)$ for both wide bands. Boole weights $(7,32,12,32,7)/90$ at five equally spaced energies are compared with Simpson weights $(1,4,1)/6$ on the two ends and center. The maximum absolute changes over 32 currents were $5.76\times10^{-12}$ for narrow cubic, $3.01\times10^{-11}$ for wide cubic and $3.60\times10^{-11}$ for the wide half-line.

Across the reported runs the largest total current imbalance was below $9\times10^{-15}$, the gap residual below $6\times10^{-15}$ and the largest absolute entry of the single-slab flux defect below $5\times10^{-12}$. These comparisons estimate numerical sensitivity. They provide no certified infinite-lattice error bound. Near-unit total current on finite grids cannot establish confinement in an infinite environment. The conditional ratios are statistical comparisons and do not establish entanglement.

## Reproduction

Run with Python, NumPy and SciPy. Diagnostics go to standard error. The first command writes the entire convergence sequence and the packet averages. An optional argument `cubic` or `line` restricts the calculation to that geometry. The second command gives the stationary kinetic moments, including the original narrow half-line control.

~~~sh
python3 -I -B cubic_verify.py > replay.csv
python3 -I -B cubic_verify.py --energy > energy.csv
~~~

The module also provides `run(sites, nodes, J, energy=5., geometry='cubic', kinetics=False)` and `packet(sites, nodes, J, geometry='cubic', kinetics=False)`. Both return a dictionary keyed by gap. Setting `kinetics=True` appends the eight unnormalized kinetic moments to the eight probability currents. Each run uses one BLAS thread. The largest grid has 528 local levels per donor.
