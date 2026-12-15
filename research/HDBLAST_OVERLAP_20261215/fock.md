# A thermal state on the full fermionic Fock space

The [one-particle construction](cold.md) lifts to a finite set of fermion
modes. Its bath generator obeys Kubo–Martin–Schwinger (KMS) symmetry on
**all observables** at positive temperature. This preserves the entire
Gibbs density matrix, including its higher correlations. We give a direct
verification for this particular choice of rates and coherent correction.

## Jump pairs

Use units with $\hbar=k_B=1$. Let $h$ be diagonal with positive entries,
$c_i$ canonical fermion annihilators, $F_{ij}=\langle c_j^\dagger c_i\rangle$,
and $\widehat M=\sum_{ij}c_i^\dagger M_{ij}c_j$. For $T>0$ write

$$
\rho=Z^{-1}e^{-\widehat h/T},\qquad S=\rho^{1/2},\qquad
x_i=e^{-h_i/(2T)},\quad f_i=\frac{x_i^2}{1+x_i^2},\quad
D_i=\sqrt{f_i(1-f_i)} .
$$

Take any factorization $\Gamma=\sum_a v_a v_a^\dagger\succeq0$.
For each column $v=v_a$ use two jumps

$$
J_-=\sum_i v_i^*\sqrt{1-f_i}\,c_i,\qquad
J_+=\sum_i v_i\sqrt{f_i}\,c_i^\dagger .
$$

Since $Sc_i^\dagger S^{-1}=x_i c_i^\dagger$, the involution
$J\mapsto SJ^\dagger S^{-1}$ interchanges the two. The matrices

$$
A_{ij}=\Gamma_{ij}\sqrt{f_i f_j},\qquad
B_{ij}=\Gamma_{ij}\sqrt{(1-f_i)(1-f_j)},\qquad R=A+B
$$

give the total jump intensity
$G=\sum_J J^\dagger J=(\operatorname{tr}A)I+\widehat{B-A}$ by the canonical anticommutation
relations. The sum includes both signs and all columns.

## Why the coherent term matters

Write the bath action in the Heisenberg picture as

$$
\mathcal D(X)=\sum_J J^\dagger XJ-W^\dagger X-XW,\qquad
W=G/2+i\widehat K,\qquad K=K^\dagger .
$$

The KMS inner product is
$\langle X,Y\rangle_\rho=\operatorname{tr}(S X^\dagger S Y)$. Cyclicity of the trace gives the
KMS adjoint of each jump map by replacing $J$ with $SJ^\dagger S^{-1}$.
Thus the sum over paired jumps is self-adjoint. For the drift terms,
the same trace calculation gives self-adjointness if $WS=SW^\dagger$.
In the occupation basis with $S_{nn}=s_n$, this condition together with
$W+W^\dagger=G$ fixes

$$
W_{mn}=G_{mn}\frac{s_m}{s_m+s_n}.
$$

A nonzero off-diagonal $G_{mn}$ transfers a particle from $j$ to $i$,
so $s_m/s_n=x_i/x_j$. The fermionic sign multiplies both sides equally.
On the diagonal $W_{nn}=G_{nn}/2$. This constructs the required correction

$$
iK_{ij}=\frac{(B-A)_{ij}}{2}\frac{x_i-x_j}{x_i+x_j}
=\frac{R_{ij}}{2}\frac{D_i-D_j}{D_i+D_j}.
$$

The last step uses $A_{ij}=x_i x_j B_{ij}$ and $D_i=x_i/(1+x_i^2)$.
It also holds when an entry vanishes. Consequently
$L=R/2+iK$ has $L_{ij}=R_{ij}D_i/(D_i+D_j)$.

Now $\mathcal D(I)=0$ implies
$\operatorname{tr}(\rho\mathcal D(X))=\langle\mathcal D(I),X\rangle_\rho=0$.
The bare evolution $i[\widehat h,X]$ is anti-self-adjoint in this product
and also preserves $\rho$. Only the bath part, including $K$, has been
shown KMS symmetric.

## Reduction to occupations

For $X=c_j^\dagger c_i$ use
$[X,c_k]=-\delta_{jk} c_i$ and $[X,c_k^\dagger]=\delta_{ik} c_j^\dagger$.
Insert these in the dissipator for each jump,
$(J^\dagger[X,J]+[J^\dagger,X]J)/2$.
Loss contributes $-\{B,F\}/2$ and gain contributes $A-\{A,F\}/2$.
Adding both Hamiltonian terms gives the closed equation

$$
\dot F=-i[h,F]+A-LF-FL^\dagger .
$$

This reduction requires no Gaussian assumption on the initial state.
The proof allows equal energies and singular $\Gamma$. It does not
establish a unique stationary state, mixing rate, or microscopic origin
for the dynamics. At $T=0$ the vacuum density loses full rank. The
finite-temperature formulas have a limit at fixed spectrum, but the
weighted product becomes degenerate and the inverse $S^{-1}$ is unavailable.

## Independent numerical checks

Run `python3 -I -B cold_check.py` with NumPy and SciPy.
[The script](cold_check.py) constructs signed annihilation matrices in the
eight-dimensional occupation basis. It builds $W$ from the **many-body**
energies before consulting the proposed one-particle $L$. It checks the
full $64\times64$ bath generator in a KMS-normalized operator basis for
$T>0$, preservation of the identity and thermal state, and all nine
quadratic observable equations as matrix identities. The zero-temperature
case checks the limiting energy-loss matrix and its Fock lift.

The two spectra $(0.5,1,2.5)$ and $(1.25,0.5,1.25)$, two complex coupling
matrices of ranks one and three, and $T=0,0.008,0.5,1,25$ give 20 cases,
16 positive-temperature KMS checks and 180 observable identities.
The absolute comparison tolerance is $2\times10^{-12}$.
For the first spectrum and rank one, the least eigenvalue of
$L^\dagger h+hL$ moves from $0.18269551$ at zero temperature to
$-0.37069521$ at $T=25$. A thermal fixed point alone therefore cannot
justify applying the cold energy-loss inequality at finite temperature.

## Related work and scope

[Ding et al.](https://arxiv.org/html/2404.05998v2) develop KMS-balanced
Gibbs samplers with discrete jump operators and discuss the structural
theory behind those constructions. [Pei et al.](https://arxiv.org/html/2611.24911v1)
study a nonsecular equation with **time-reversal** KMS detailed balance
and a microscopic error estimate under additional hypotheses. Here we
verify ordinary KMS symmetry of an engineered bath part. This property
alone gives neither covariance under the bare time evolution nor the
error estimate for that separate model. The checks concern a finite
stationary bath and provide no evidence for a particular cosmological
origin.
