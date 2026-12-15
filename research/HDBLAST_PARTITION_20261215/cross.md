# Measuring the energy current on the chain

[Overview](README.md) · [Program](cross.py) · [Absorber and face equations](../HDBLAST_OUTGOING_20261215/absorber.md)

At $E=K=5$ and $L=9.7$, the chain excitation can be measured by inserting the chain Hamiltonian in a bond current. This gives an independent check on the energy carried by the localized spatial modes. The calculation uses the original complex conversion amplitudes, continuous spatial propagation and a finite chain with a distant absorber. It requires no list of spatial modes for the current measurement.

All columns are weighted by probability per incident particle, with energies in the original units. The example with 240 sites gives

| Setting | $P_{\rm tail}$ | $N_{\rm free}$ | $T_{\rm free}$ | $h_{\rm tail}$ | $D_{\rm tail}$ |
|---|---:|---:|---:|---:|---:|
| A off | 0.001979275 | 0.843947616 | 5.095597076 | 0.012891472 | −0.002995096 |
| A on | 0.001907841 | 1.427709336 | 5.168924462 | 0.012612068 | −0.003072863 |
| B off | 0.000787970 | 1.110039129 | 5.134815041 | 0.005040004 | −0.001100153 |
| B on | 0.000512702 | 0.722996922 | 5.087811104 | 0.003301713 | −0.000738202 |

The extra digits facilitate comparison between solvers. In A off, for example, a probability near 0.00198 carries chain energy near 0.01289. The localized source and occupations together contribute about −0.00300 once their persistent interaction is included.

## Spatial exits

The only propagating exterior chain state is the free ground vector. For occupation $a$ with count $n_a$ use the two ground amplitudes $r_a,t_a$ from face matching. With $\delta=1/8$ the measured free contributions are

$$
p_a=\sqrt{1+\delta n_a/E}\,(|r_a|^2+|t_a|^2),\qquad
N_{\rm free}=\sum_a p_a n_a,\qquad
T_{\rm free}=\sum_a p_a(E+\delta n_a).
$$

The absolute incident speed is one. No conditioning on reflection, transmission or escape enters these weights.

## Currents upstream of the absorber

Let $F_j(x)$ contain the occupation amplitudes at chain site $j$ and write $\chi$ for the indicator of the interaction interval. The separated tail has spatial operator $D_x=-\partial_x^2/(4K)+A(x)$ with $A=-\delta N+\chi(-C+\ell S)$. Its chain operator acts by $(hF)_j=(65/8)F_j+F_{j-1}+F_{j+1}$. On a bond from $j$ to $j+1$, evaluate

$$
\begin{aligned}
J_P&=-2\int\operatorname{Im}(F_j^\dagger F_{j+1})\,dx,\\
J_h&=-2\int\operatorname{Im}(F_j^\dagger (hF)_{j+1})\,dx,\\
J_D&=-2\int\operatorname{Im}\left[
\frac{(F'_j)^\dagger F'_{j+1}}{4K}
+F_j^\dagger A F_{j+1}\right]dx.
\end{aligned}
$$

Take the imaginary part before integrating. The free ground component alone, proportional to the same real chain vector at every position, contributes zero to the three currents. Its cross terms with evanescent fields decay outside the slab.

For a normalized spatial eigenstate $y_\beta$ with $D_xy_\beta=\beta y_\beta$, an outgoing wave $b_\beta e^{-ik_\beta j}y_\beta$ has $0<k_\beta<\pi$ and $E-\beta=65/8+2\cos k_\beta$. The sign of the plane wave gives positive velocity for the hopping convention $+1$. For a sum of propagating modes choose an orthonormal basis in every eigenspace. Orthogonality and the quadratic form of $D_x$ give

$$
(J_P,J_h,J_D)=\sum_\beta
2\sin k_\beta\,|b_\beta|^2\,(1,E-\beta,\beta).
$$

Thus the three bond measurements estimate $P_{\rm tail},h_{\rm tail},D_{\rm tail}$ directly. Multiplying the matched fields by their matrix wave numbers with the appropriate signs gives their derivatives. This allows a separate check of $J_h+J_D=EJ_P$ and of the full balance

$$
T_{\rm free}-\delta N_{\rm free}+J_h+J_D=E.
$$

Only the **sum** of localized kinetic energy, occupation shift and interaction is checked this way. Its individual terms can have off-diagonal matrix elements between distinct spatial modes. A stationary current for one such term need not give its late-time diagonal mean.

## Finite checks

Use the [projected absorber](../HDBLAST_OUTGOING_20261215/absorber.md) $-iQ_g W Q_g$ everywhere in $x$, where $Q_g$ removes the free chain ground state. For $z_j=\max(0,j-24)/(n-1-24)$ the two ramps are

$$
W_j=0.32z_j^4\quad(n=224),\qquad
W_j=2\left[\frac{z_j(1-e^{-10z_j})}{20-19z_j}\right]^2\quad(n=240).
$$

The second ramp was chosen after testing scalar wave reflections. It grows gently at first and steepens near the end. For the slow B-off mode at $\beta\simeq-1.1310597034$, the uniform-chain reflection test from the earlier study gives amplitude ratios of 0.02085 and 0.000917 respectively. Reflected components contribute with the opposite sign in the measured current. Numerical agreement of a current with a sink alone cannot exclude reflection.

Compare bonds $j=12,18,22$ and report bond 22. Evaluate two additional integrals in the free chain eigenbasis, using the finite free chain operator $h$ with ground energy subtracted. The inner products here include all sites and occupations.

$$
S_P=2\int\langle Q_g F,W Q_g F\rangle\,dx,\qquad
S_h=2\operatorname{Re}\int\langle WQ_g F,hF\rangle\,dx .
$$

The second expression is the contribution of damping to the loss rate of chain energy. Taking the real part accounts for the two orders of $h$ and the absorber. The program checks $S_P$ against $J_P$ and the spatial deficit, and $S_h$ against $J_h$. These are numerical tests on the finite fields. The projection has small nonlocal tails and the bond measurements occur at finite distances.

Run `python3 -I -B cross.py` with the earlier sibling studies in place. Romberg integration uses 512 subintervals in the slab and in each exterior segment of length 12. In a separate 240-site run, setting `nsteps=1024, xmax=16.` in `cross` changed the five columns by less than $2\times10^{-12}$. The standard run gave matching, sink and energy balance residuals below $2\times10^{-12}$. The largest absolute change on varying the ramp and chain length was about $2.25\times10^{-7}$, for $h_{\rm tail}$ in B off. These fixed-energy comparisons provide no rigorous error bounds for the infinite chain or an energy average.
