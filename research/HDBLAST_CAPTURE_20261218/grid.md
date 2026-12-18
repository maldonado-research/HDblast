# Independent recoil check by lattice diagonalization

[Calculation](grid.py) · [Grid results](grid.csv) · [Scattering theory](scattering.md)

The incoming particle has kinetic energy $E=2.25$ and the target starts in its vacuum. A separate calculation averages a uniform incident energy density over $[2.24,2.26]$. The coupling at the origin has strength $\lambda=2$ and connects the vacuum to the odd donor state $D_-$. With either donor splitting the particle deposits about 0.5562 energy units per incident particle. The fraction that remains on the donors is much more sensitive to the splitting.

| Incident energy | Half-split $h$ | Elastic $R$ | Elastic $T$ | All excitation $P$ | Mean energy loss | Late donor probability |
|---|---:|---:|---:|---:|---:|---:|
| 2.25 | 0 | 0.154369118 | 0.368572407 | 0.477058475 | 0.556197376 | 0.225904694 |
| 2.25 | 0.00125 | 0.154369217 | 0.368572253 | 0.477058530 | 0.556197799 | 0.000059053 |
| Uniform packet | 0 | 0.154373005 | 0.368569044 | 0.477057951 | 0.556198546 | 0.225902943 |
| Uniform packet | 0.00125 | 0.154373105 | 0.368568890 | 0.477058005 | 0.556198969 | 0.000059052 |

All probabilities are per incident particle. The center-energy late donor value is the stationary integrand of the packet formula. The last column combines the directly matched transmission with a separate infinite-lattice calculation. A finite lattice has recurrences, and one cannot infer an infinite-volume atom by seeing a large finite-box weight.

## Finite target

The two donors have energies $d\pm h$ with $d=1/8$. They couple with strength $g=\sqrt{ad}$ to sites $(0,0,0)$ and $(1,0,0)$ on one cubic lattice. Its diagonal is $a=0.48$ and nearest-neighbor hopping is $-J=-a/6$. The target excitation Hamiltonian $H_h$ includes both donors, the lattice and these couplings. The excited channels carry the additional offset $\Omega=1$.

Truncate the three relative coordinates to
$$
 1-s\le n_1\le s,\qquad |n_2|,|n_3|\le s-1 .
$$
Omit bonds crossing the faces and keep the diagonal $a$ even at boundary sites. Reflections in the transverse coordinates and their interchange leave both contacts fixed. The invariant subspace contains all reachable states. Its transverse basis consists of normalized sums over sites with the same unordered pair $\{|n_2|,|n_3|\}$. Between any two such orbits divide the number of directed bonds by the square root of the product of orbit sizes. Including all $2s$ longitudinal slices and both donors gives $2+s^2(s+1)$ modes. For $s=2,3$ the script also solves the full Cartesian problem and checks the reduction.

Diagonalize this real symmetric matrix. For eigenvalues $e_j$ and eigenvectors $U_j$, set $c_j=\langle U_j,D_-\rangle$, $k_0=\sqrt E$ and $k_j=\sqrt{E-\Omega-e_j}$ for $j\ge1$. The first two columns of spectral averages in the CSV are
$$
 L=\sum_j |c_j|^2/k_j,\qquad Y=\sum_j |c_j|^2 k_j .
$$
Here $L$ equals $N_h(E)$ in the scattering note. All modes are open throughout the sampled energy range.

## Direct contact solve

Let $K=\operatorname{diag}(k_0,k_1,\ldots)$ and let $C$ have real entries $C_{0j}=C_{j0}=\lambda c_j$ with all other entries zero. For a column $b$ incident from the left use plane waves of amplitudes $b,r,t$ for incidence, reflection and transmission. Continuity at the contact and the derivative jump give
$$
 t=b+r,\qquad (2iK-C)t=2iKb .
$$
We solve these equations numerically with both conversion directions present. Eliminating the excitation indices first keeps the sparse factorization small. A dense solve checks the smaller systems. The first incident column is the vacuum. The second has zero vacuum amplitude and $b_j$ proportional to $c_j/k_j$, normalized to $b^*Kb=k_0$. The two transmitted and reflected columns satisfy $t^*Kt+r^*Kr=k_0 I_2$. The code also verifies that the second input's probability to emerge in vacuum equals the first input's total excitation probability.

For the vacuum input, $R=|r_0|^2$, $T=|t_0|^2$ and each excited channel contributes the combined outgoing current
$$
 P_j=\frac{k_j}{k_0}(|r_j|^2+|t_j|^2),\qquad
 P=\sum_j P_j,\qquad
 Q=\sum_j (\Omega+e_j)P_j.
$$
Thus `mean_loss` is $Q$ including elastic events, and `conditional_loss` is $Q/P$. The outgoing kinetic energy is computed independently as $E(R+T)+\sum_j k_j^2P_j$. The script checks $R+T+P=1$, kinetic energy plus $Q=E$, and $Q/P=E-Y/L$. The columns `norm_defect`, `energy_defect` and `jump_residual` report the absolute current imbalance, energy imbalance and largest absolute entry of the derivative-jump residual.

For the packet use eight Gauss–Legendre nodes after mapping to $[2.24,2.26]$ with weights normalized to sum to one. Average the individual currents and energy contributions before forming the conditional mean. The packet jump residual is the maximum across nodes. Four nodes supply a quadrature check.

## Separating the bound and freely propagating channels

The [infinite-lattice calculation](threshold.md) identifies one accessible bound state with energy $e_b$, odd spectral mass $m_b$ and donor probability $Z_b$. We obtain its parameters independently by an angular integral. Put $x=y/a\ge0$, $\xi=1+3x/2+\sin^2(k/2)$ and $w(x)=W(-y)$. Integrating over two lattice momenta gives
$$
 w=\frac3{\pi^2}\int_0^\pi\frac{\mathcal K(\xi^{-2})}{\xi}\,dk,\qquad
 B=-w'=\frac9{2\pi^2}\int_0^\pi\frac{\mathcal E(\xi^{-2})}{\xi^2-1}\,dk\quad(x>0).
$$
The complete elliptic integrals use the parameter convention. The substitution $k=\pi u^2$ resolves the logarithmic endpoint for $w(0)$. At $h=0$ symmetry gives $e_b=0$ and $m_b=Z_b=[1+dw(0)/a]^{-1}$. The other bound state is even and inaccessible to this input.

For $h=0.00125$ solve for the zero of the smaller eigenvalue of
$$
 \begin{pmatrix}
 2d+y-d(2+x)w&h\\h&y+dxw
 \end{pmatrix}.
$$
Let $p_+,p_-$ be the squared even and odd entries of its normalized null vector. Then
$$
 e_b=-y,\qquad
 Z_b=\left[1+\frac da\{p_+[(2+x)B-w]+p_-(w-xB)\}\right]^{-1},
 \qquad m_b=p_-Z_b .
$$
Numerically $e_b\simeq-0.047243429855$, $m_b\simeq0.000238960287$ and $Z_b\simeq0.5727476344$.

For each incident energy multiply $m_b$ by the factor `atom_kernel` equal to $\lambda^2 T/(2 k_0\sqrt{E-\Omega-e_b})$ using the directly matched vacuum transmission probability. This gives `bound`. The freely escaping pair contribution `free` is $P$ minus `bound`, while `donor` is $Z_b$ times `bound`. The deposited energies are $(\Omega+e_b)$ times `bound` and the remaining part of $Q$. These columns use the same infinite-lattice atom data at every box size. Only the smooth incident currents and transmission factor vary with the box.

## A uniform estimate of the truncation error

Here is a bound on replacing the infinite lattice by the box for the smooth observables above. It applies before numerical roundoff, with $2.24\le E\le2.26$ and $|h|\le0.00125$.

**Spectral enclosure.** Let $X$ be cubic adjacency divided by six and let $v$ be any unit vector supported on the two neighboring contact sites. Then $|\langle X\rangle_v|\le1/6$, $\langle X^2\rangle_v=1/6$ and $\|X\|\le1$. For $c>1$ the exact identity
$$
 \frac1{c-u}=\frac1c+\frac{u}{c^2}+\frac{u^2}{c^2(c-u)}
$$
bounds either sign of $\langle(c\pm X)^{-1}\rangle_v$ by $f(c)=1/c+1/[6c(c-1)]$. Apply the Schur complement to $H_h+0.10I$ and $0.98I-H_h$ respectively. The two inequalities
$$
 d f(1+0.10/a)<d-|h|+0.10,\qquad
 d f(0.98/a-1)<0.98-d-|h|
$$
give $-0.10I\le H_h\le0.98I$. This enclosure passes to all compressions.

**Matched polynomials.** A path from the donors to an omitted site and back to the donors takes at least $2s+2$ steps, including the two donor bonds. Thus spectral averages of polynomials of degree at most $n=2s+1$ agree exactly. Write $e=0.44+0.54 z$ with $|z|\le1$, and choose $0<u<1$ by
$$
 (u+u^{-1})/2=(E-\Omega-0.44)/0.54.
$$
The Legendre generating function gives
$$
 (E-\Omega-e)^{-1/2}=\sqrt{2u/0.54}\sum_{j\ge0}u^j P_j(z).
$$
Here $P_j$ denotes a Legendre polynomial. Its absolute value on this interval is at most one. Throughout the packet $u<\rho=0.389$ and the prefactor is below 1.201. Truncate at $n$ for $L$. For $Y$ multiply the expansion truncated at $n-1$ by $E-\Omega-e\le1.36$. The errors in the two spectral averages obey
$$
 \epsilon_L=2(1.201)\rho^{n+1}/(1-\rho),\qquad
 \epsilon_Y=1.36\epsilon_L/\rho
$$
as upper bounds, with the factor two accounting for both probability measures.

**Propagation to currents.** Eliminating the excitation amplitudes gives $T=(1+r)^{-2}$, $R=r^2T$ and $P=2rT$ with $r=L/\sqrt E$ at $\lambda=2$. Each derivative in $L$ has magnitude at most $2/\sqrt E<1.338$. Also $1/L,Y\le\sqrt{1.36}<1.167$. The fixed-energy conditional loss $E-Y/L$ therefore changes by at most $\epsilon_c=1.167\epsilon_Y+1.167^3\epsilon_L$. Using $P\le1/2$, the error in $Q$ is bounded by $2.26(1.338)\epsilon_L+\epsilon_c/2$.

At $s=12$ the resulting limits are $8.58\times10^{-11}$ for $L$, $3.00\times10^{-10}$ for $Y$, $1.15\times10^{-10}$ for each of $R,T,P$, and $5.03\times10^{-10}$ for $Q$. The same bounds hold for their normalized packet averages. The script checks the scalar inequalities with rational arithmetic. These estimates cover the box approximation only. Energy quadrature, the separate atom calculation and floating-point operations are checked numerically.

## Reproduction and comparisons

Run `python3 -I -B grid.py` with NumPy and SciPy installed. It checks [grid.csv](grid.csv) and, when present beside it, the 44 stationary and packet entries in [capture.csv](capture.csv). An alternative reference may be supplied with `--capture FILE`. The optional `--write` flag regenerates the grid table.

In the reference run, the largest change from $s=10$ to $s=12$ at the central energy and from $s=8$ to $s=12$ for the packet was below $7\times10^{-15}$. The four- and eight-node packet rules differed by less than $7\times10^{-15}$. The largest distance to the separately computed capture intervals was below $7\times10^{-16}$ after conversion to floating point. The replay allows $10^{-11}$ absolute numerical variation.
