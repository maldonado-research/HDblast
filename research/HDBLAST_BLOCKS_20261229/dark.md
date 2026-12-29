# A phase rotation can suppress exchange at every area

[Study](README.md) · [Bounds](dark.csv) · [Calculation](dark.py) · [Integer check](phase_check.py) · [Cartesian check](cartesian_blocks.md)

Consider a rotation $R(\phi)=\exp(-i\phi t_1)$ of the first oscillator just before exchange. It preserves all initial joint count probabilities and the free energy. At $\phi=\pi/2$ almost all of the projected field lies in a subspace on which the exchange vanishes. This gives a test of phase sensitivity even when the interaction area $\theta$ is unknown.

| Full grid | Unrotated at $\theta=0.15$, lower | Rotated by $\pi/2$, upper at any area | Rotation within 0.15 radians of $\pi/2$, upper at any area |
|---|---:|---:|---:|
| Centered | 0.024372218 | 0.000028369 | 0.007216082 |
| Offset | 0.026193890 | 0.000148478 | 0.022597903 |
| Ground control | 0.025567254 | 0.000065284 | 0.015411675 |

Entries bound the probability of odd $t_1$ conditional on the supplied numerical projections. Lower bounds use only nine sectors. Upper bounds include the entire uncomputed tail. The inequalities separate these settings on all four grids for each preparation. The strongest limits depend on grid resolution. For instance, the offset upper bound at exactly $\pi/2$ ranges from 0.000148478 to 0.000804022.

The phase shift is a hypothetical intervention. A common free delay multiplies a block by $e^{-i E\tau}$ and cannot produce it. The response also occurs for the switch alone, so this test cannot identify a blast. Additional interactions or a varying relative phase during exchange may destroy the protection.

## One stationary direction in each initial radial space

Use $V=A+A^\dagger$ with $A=a^\dagger\sum_\alpha c_\alpha^\dagger B_\alpha$, $B_\alpha=b^{\mathsf T}T^\alpha b$ and real trace-orthonormal symmetric traceless tensors, as in the [exchange model](../HDBLAST_PROBE_20261229/scattering.md). At fixed even $N,E$, abbreviate the normalized initial radial products as $|t\rangle$ for

$$
 t=t_1,\qquad t_2=3N-E-2t,\qquad t_3=E-2N+t .
$$

Use every even $t$ with nonnegative occupations. Put $j=t_2/2$, $k=t_3/2$, and write $S_n^\dagger$ for the sum of squared creators at level $n$. For each adjacent pair $t,t+2$, both $A|t\rangle$ and $A^\dagger|t+2\rangle$ are **positive multiples of the same vector**,

$$
 (a^\dagger)^{t+1}(S_2^\dagger)^{j-2}(S_3^\dagger)^k
 \sum_\alpha c_\alpha^\dagger B_\alpha^\dagger|0\rangle .
$$

Indeed $B_\alpha$ acting on $(S_2^\dagger)^j$ on vacuum contributes $4j(j-1)B_\alpha^\dagger(S_2^\dagger)^{j-2}$ because the trace term vanishes. Acting with $c_\alpha$ on $(S_3^\dagger)^{k+1}$ gives $2(k+1)c_\alpha^\dagger(S_3^\dagger)^k$ on vacuum. Distinct pairs have distinct odd first counts. Using the singlet factors, the two squared norms are

$$
 f_t^2=\tfrac1{12}(1+t)(9+t_3)t_2(t_2-2),\qquad
 g_{t+2}^2=\tfrac1{12}(t+2)(t_3+2)t_2(t_2+2).
$$

Unused outer transitions vanish. The kernel of $V$ **restricted at its input to these radial products** thus has dimension one, including blocks with a single product. Every adjacent pair imposes $f_t d_t +g_{t+2}d_{t+2}=0$. This says nothing about extra zero modes outside that input space. With a positive normalization $Z$ chosen to give unit norm, a solution is

$$
 |d\rangle=\sum_t d_t|t\rangle,\qquad
 d_t=\frac{(-1)^{t/2}}{\sqrt Z}
 \prod_{n=1}^3\sqrt{\frac{(n^2/2)_{t_n/2}}{(t_n/2)!}} .
$$

Here $(z)_k$ denotes a rising factorial. This direction is stationary in the interaction picture even when the other components evolve outside the radial products.

A second construction uses the normalizable squeezed product
$|s\rangle\propto\exp[\sum_n r_n S_n^\dagger/2]|0\rangle$ for $|r_n|<1$. Each annihilator acting on it equals $r_n$ times its creator acting on it. Commuting through a second annihilator adds only a trace that drops out of $B_\alpha$. Thus

$$
 V|s\rangle=(r_2^2+r_1r_3) a^\dagger
 \sum_\alpha c_\alpha^\dagger B_\alpha^\dagger|s\rangle .
$$

Choosing $r_1=r_2=-r_3\ne0$ and projecting onto $N,E$ gives the same direction up to overall phase. No squeezed-product assumption enters the numerical bounds.

## Bounds with an entangled pump

Write the unnormalized block as $\sum_t |t\rangle x_t$ with arbitrary pump or purification vectors. Its weight $w=\sum_t\|x_t\|^2$ and protected weight $D=\|\sum_t d_t x_t\|^2$ are conserved. The protected part contributes no odd counts, so the block contributes at most $w-D$ to odd probability. In the [three-state sectors](../HDBLAST_PROBE_20261229/finite.md), $w-D$ is exactly the oscillation weight, giving a check against the earlier result.

Independent random phases at the three levels erase the off-diagonal terms in $D$. The rotation $\phi=\pi/2$ instead multiplies each $x_t$ by $(-1)^{t/2}$, replacing $d_t$ by $|d_t|$ in the initial overlap. For $z_{ij}=\langle x_i,x_j\rangle$ and a rotation error $\delta$, the drop in $D$ is bounded above by $L|\delta|+Q\delta^2$, where

$$
 L=2\sum_{i<j}|d_i d_j\operatorname{Im}z_{ij}|(j-i),\qquad
 Q=\sum_{i<j}|d_i d_j\operatorname{Re}z_{ij}|(j-i)^2 .
$$

This follows from $|\sin x|\le |x|$ and $1-\cos x\le x^2/2$. The same error estimate applies around zero phase. The dephased preparation is invariant to this operation.

For a count event $P$, put $q=\langle d|P|d\rangle$. For $D>0$ in a normalized block, the squared overlap with the protected direction tensored with the normalized projected pump is $D/w$. Cauchy–Schwarz on the event and its complement bounds its square root by $\sqrt{pq}+\sqrt{(1-p)(1-q)}$ where $p$ is the evolved event probability conditional on the block. Solving gives an upper bound on its **unconditional** contribution,

$$
 U(q)=\begin{cases}
 w & D\le wq,\\
 (\sqrt{qD}+\sqrt{(1-q)(w-D)})^2 & D>wq .
 \end{cases}
$$

The lower bound is $w-U(1-q)$. For $D=0$ these reduce to the trivial range $[0,w]$. Summing these inequalities for the thresholds $t_1\ge k$ bounds the mean first count. A one-product block is frozen exactly. Bounds on different thresholds need not be saturated at the same area.

## Reproduction and tails

Run `python3 -IB dark.py` and `python3 -IB phase_check.py` with the previous probe directory alongside this one. The first checks the three modes **prepared**, **dephased** and **shifted** against [dark.csv](dark.csv). Use `--write` on the first script to regenerate. It uses [weights](weights.csv) and the [low](cross.csv) and [high](high.csv) within-block coherences through $N=60$. It checks the adjacent cancellation, projection triangle inequalities, earlier sector weights and consistency with the [initial count moments](../HDBLAST_PROBE_20261229/correlations.csv).

The columns **odd_max** and **delta_min**, **delta_max** give all-area bounds on odd probability and the change in mean $t_1$. The suffixes **tail_30** and **tail_60** restrict those contributions to $N>30$ and $N>60$. The missing mass above 60 can contribute at most its weight to odd probability. Subtracting projected count moments from the full moments $(X,4Y,9Z)$ leaves residuals $(r,s,t)$. Since the changes obey $\Delta t_3=\Delta t_1$ and $\Delta t_2=-2\Delta t_1$ in each block, nonnegative final means give $-\min(r,t)\le\Delta\langle t_1\rangle_{N>60}\le s/2$. Mean bounds use floating-point arithmetic. The columns **phase_linear**, **phase_quadratic** sum $L,Q$ and **odd_max_phase15** includes phase uncertainty of 0.15 radians.

The independent phase check obtains $d_t^2$ by rational recurrence and brackets $|d_i d_j|$ to width $10^{-40}$ using integer square roots. It rounds the shifted protected weight down, the error terms up, and the unrotated three-state oscillation weights down. For $N=4,6,\ldots,20$ it lower-bounds $\sin^2(0.15\sqrt{10N-26})$ by using the degree-32 upper Taylor bound on the double-angle cosine. All omitted terms decrease in magnitude. The resulting directed bounds use the same decimal projections for both settings. They control arithmetic on those inputs, leaving numerical preparation error, omitted physical levels and the validity of the single-channel Hamiltonian open.
