# Independent check with a distant absorber

[Overview](README.md) · [Program](absorb.py) · [Slab matching](../HDBLAST_SLAB_20261215/numerical.md)

At $K=E=5$ and $L=9.7$, a calculation with a complex absorbing potential gives the following fractions of the incident current. The two internal-current columns come from integrating the current through a chain bond. The final two columns give the spatial probabilities with the longer chain.

| Preparation | Internal, 160 sites | Internal, 224 sites | Reflected | Transmitted |
|---|---:|---:|---:|---:|
| One donor | $<10^{-10}$ | $<10^{-10}$ | 0.000215863 | 0.999784137 |
| A off | 0.001979279 | 0.001979275 | 0.014671510 | 0.983349215 |
| A on | 0.001907837 | 0.001907841 | 0.004216637 | 0.993875522 |
| B off | 0.000788087 | 0.000787933 | 0.012789247 | 0.986422820 |
| B on | 0.000512698 | 0.000512702 | 0.004828723 | 0.994658574 |

The extra digits show sensitivity to the absorber. These are finite numerical tests. In particular, conservation in the presence of the absorber does not bound the reflection from that absorber.

The one-donor control has a stronger energetic check. On the complement of the environment ground state the free chain energy is at least $49/8$. The occupation part of the one-donor Hamiltonian is bounded below by the lowest eigenvalue of $\left(\begin{smallmatrix}0&-1\\-1&-1/8\end{smallmatrix}\right)$ since the compressed reflection has norm at most one. That eigenvalue is $-(1+\sqrt{257})/16>-9/8$. Thus energy 5 is strictly below the threshold for this internal escape in the one-donor model.

## Finite problem

Use the free finite-chain basis, ground energy subtraction and original complex conversion matrices of the [slab code](../HDBLAST_SLAB_20261215/scatter.py). Drop the disconnected redirected state when redirection is off. Index $n$ sites from zero, write $Q_g$ for the complement of the free chain ground vector and set

$$
W_j=\eta\left(\frac{\max(0,j-24)}{n-1-24}\right)^4,
\qquad (n,\eta)=(160,0.35),\ (224,0.32).
$$

In both spatial regions replace $B_i$ by $\widetilde B_i=B_i-iQ_g W Q_g$. Extending the absorber to all $x$ collects the evanescent tails of modes bound to the slab. Projecting it leaves the free propagating channels exactly unchanged and avoids damping the incoming wave. This projection makes the sink slightly nonlocal in the site basis. The unprojected ramp starts where the free ground amplitude, proportional on the half-line to $(-1/8)^j$, is already tiny.

Work in one common basis. Form both matrix velocities, exterior $v$ and interior $u$, from

$$
p(B)=e^{i\pi/4}\sqrt{-i(I-B/E)}
$$

using the principal matrix square root on the right. The rotation keeps real open and closed channels away from the branch cut and selects decay in the direction of propagation. This avoids the need for a well-conditioned eigenbasis of the dissipative matrices. With $Z=\exp(2i\sqrt{KE}\,L u)$ and incident vector $h$, the face equations give

$$
[v+u\pm(v-u)Z](f\pm g)=2h,
\qquad r=f+Zg-h,\qquad t=Zf+g.
$$

Only the free ground channel propagates in each occupation sector outside. Weight its reflected and transmitted squared amplitudes by $\sqrt{1+N/(8E)}$ and sum over occupations to obtain $R,T$.

## Current measurement and checks

For the matched field $F_j(x)$, with the occupation vector at site $j$ written as a column, the chain hopping $+1$ gives the current toward increasing site number. With incident speed one, compare

$$
J_j=-2\int\operatorname{Im}(F_j^\dagger F_{j+1})\,dx,
\qquad
D=2\int\sum_j W_j\|(Q_gF)_j\|^2\,dx,
\qquad 1-R-T .
$$

The stationary continuity equation gives $D=1-R-T$ for the finite dissipative system. The program also measures $J_{12},J_{23},J_{24}$ upstream of the ramp. All three agree with the sink numerically, including the effect of the projection. It would be inconsistent to integrate only inside the slab. For example, in A off at 224 sites, the portion of $D$ inside the slab is about 0.001959.

Run `python absorb.py` with NumPy and SciPy and the two earlier research directories in place. The script uses matrix exponential steps and Romberg integration with 512 subintervals in the slab and another 512 on each exterior segment of length 12. The pure propagating ground component alone has zero chain current and zero sink. In a separate refinement with 1024 subintervals and exterior length 16, both off cases at 224 sites changed by less than $10^{-11}$ in the reported fluxes.

With the absorber disabled, A off at 96 sites reproduces the earlier finite reflection of 0.017997790186. With absorption enabled, a reference run had maximum derivative matching error below $2\times10^{-14}$ in scaled units. The largest absolute discrepancy of a measured chain current or sink from $1-R-T$ was below $3\times10^{-13}$. Changing the absorber and cutoff changed the largest individual flux by about $2.3\times10^{-7}$.

## Why B off is sensitive

The slow B-off mode with $\beta\simeq-1.1310597034$ has $2\cos k=E-65/8-\beta$ with $0<k<\pi$. For the outgoing wave $e^{-ikj}$ the speed is $2\sin k\simeq0.156$. Test the ramp on this scalar mode alone in a uniform chain, ignoring the ground projection. Starting from the hard end $q_n=0$, iterate the ratio $q_j=F_j/F_{j-1}$ down to $j=25$ by

$$
q_j=(2\cos k+iW_j-q_{j+1})^{-1}.
$$

The ratio of reflected to incident amplitude in absolute value is $|(q_{25}-e^{-ik})/(q_{25}-e^{ik})|$. It decreases from about 0.079 to 0.021 between the two runs. This illustrates how a weakly populated slow mode can limit convergence. It is a single-mode diagnostic, and a rigorous error bound for the interacting system would require further analysis.
