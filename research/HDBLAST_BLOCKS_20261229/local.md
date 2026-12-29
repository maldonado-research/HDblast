# Can a short local interaction isolate the exchange?

[Study](README.md) · [Inputs](weights.csv) · [Overlaps](cross.csv) · [Results](local.csv) · [Checks](local.py)

**A nonnegative quartic pulse fails a test of selectivity.** Resolve the initial and final free energy and particle number. For the released pair states, one competing channel has a leading probability coefficient at least 3.39 times the resonant odd-count coefficient. The ratio exceeds 15.10 for all twelve preparations restricted to initial particle number at most 30. Including the higher occupations still gives a ratio above 15.12 conditional on the earlier numerical moments. This is a weak-pulse result. The protocol retains interference within each measured sector.

## A candidate local action

Use the three complete harmonic levels of the [exchange study](../HDBLAST_PROBE_20261229/scattering.md), in conformal time. Let $u$ be a unit four-vector, $Y_i=2u_i$ and $Z_\alpha=\sqrt{12}\,u^T T^\alpha u$, with the same trace-orthonormal real symmetric traceless matrices. Use angular **average** on the unit three-sphere, so these functions have unit norm. Write $d=(a,Y\cdot b,Z\cdot c)$ and

$$
 \phi=\sum_{n=1}^3\frac{d_n e^{-in\eta}+d_n^\dagger e^{in\eta}}{\sqrt{2n}},
 \qquad H_I=\kappa(\eta)\int {:}\phi^4{:}\,\frac{d\Omega}{2\pi^2},
 \qquad \theta=\int\kappa\,d\eta.
$$

This is the three-level projection of a local vertex. Normal order in the free vacuum. The quartic coefficient $\kappa$ is nonnegative in this field normalization. It would be $\lambda/24$ for a $\lambda\phi^4/4!$ potential in the same convention. An external switch supplies or removes energy. The model does not derive this switch or its stress from the shell.

The moment $\int Y_iY_jZ_\alpha\,d\Omega/(2\pi^2)=2T^\alpha_{ij}/\sqrt3$ gives exactly unit coefficient inside the vertex for $A=a^\dagger\sum_\alpha c_\alpha^\dagger b^TT^\alpha b$ and its adjoint. Let $(x,t,z)=(t_1,t_2,t_3)$, $N=x+t+z$, $E=x+2t+3z$. The resonant terms also include elastic shifts. The potential $1+1+1\leftrightarrow3$ vanishes by the zero angular mean of $Z_\alpha$.

## Two competing outcomes

Start in the separate radial singlets with even counts at each level. Scale a fixed pulse shape to zero area. Compare probabilities divided by $\theta^2$ in this limit. The first-order amplitudes suffice since both events start at zero probability. One may impose a finite occupation cutoff high enough to include all one-vertex outputs of each input sector.

* At $\Delta(E,N)=(0,0)$, odd final $x$ has coefficient $R=\langle (A+A^\dagger)^2\rangle$. The exchange norms squared on a radial input are $F=(x+1)(z+9)t(t-2)/12$ and $I=xz(t+4)(t+6)/12$. Thus $R\le 2\langle F+I\rangle$, including all coherent interference.
* At $\Delta(E,N)=(4,2)$, project onto the separate radial singlets. Occupation changes must be $(j,2-2j,j)$ with absolute sum at most four. Only $j=0$ reaches all-even counts. Different input triples reach orthogonal output triples. The projected vertex, omitting its phase, is
  $S_2^\dagger(3x+t+z)/2$ with $S_2=\sum b_i^2$.
  The contribution from $a^\dagger a$ uses $\int Y_iY_j=\delta_{ij}$ in average measure. The four-$b$ term uses $\int Y_iY_jY_kY_l=\frac23(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})$. Projecting $c_\alpha^\dagger c_\beta$ gives $\delta_{\alpha\beta}z/9$ and $\sum Z_\alpha^2=9$. Since $\|S_2^\dagger|t\rangle\|^2=(t+2)(t+4)$, this outcome has coefficient

$$
 L=\frac{|\int\kappa e^{4i\eta}d\eta|^2}{\theta^2}\langle J\rangle,
 \qquad J=\frac{(3x+t+z)^2(t+2)(t+4)}4 .
$$

The [expansion bound](../HDBLAST_PROBE_20261229/clock.md) leaves less than $0.36$ in conformal time after release duration $0.15$, conditional on the inherited expanding branch and nonnegative density and mass. Center the time interval at zero. The real part of $e^{4i\eta}$ then stays above $\cos(0.72)$, so positivity of the switch imposes a lower bound even with arbitrary pulse shaping. The occupation inequality follows by expansion,

$$
\begin{aligned}
4[J-12(F+I)]={}&(3x-z)^2(t+2)(t+4)+4xzt(t+10)\\
 &+xt(6t^2+120)+zt(2t^2+8t+24)\\
 &+t(t^3+6t^2-28t+72)\ge0 .
\end{aligned}
$$

The final quadratic $6t^2-28t+72$ has negative discriminant. Consequently

$$
 L\ \ge\ 6\cos^2(0.72)\,R\ >\ 3.391\,R\quad (R>0).
$$

The initial joint measurement is essential to this comparison. An unmeasured coherent preparation can have interference between different $(E,N)$ sectors. The result also depends on the local vertex, normal ordering and sign restriction. It gives neither a net energy gain nor a thermalization rate.

## Numerical size

Use unnormalized weights with $N\le30$ in both outcomes. For each triple with $t\ge4$, add to $\langle F+I\rangle$ twice the real pump overlap with $(x+2,t-4,z+2)$ times $\sqrt{F_{\rm left} I_{\rm right}}$ to obtain $R$. This product follows from the radial matrix element of $A^2$. The [table](local.csv) rounds down and uses an upper bound on $R$ in the ratio.

| Full grid | Weight kept | $R$ | Lower bound on $L$ | Lower bound on $L/R$ |
|---|---:|---:|---:|---:|
| Centered | 0.99925 | 30.4257 | 476.24 | 15.65 |
| Offset | 0.99101 | 135.2376 | 2042.18 | 15.10 |
| Switch alone | 0.99443 | 88.2890 | 1336.48 | 15.13 |

The small tail in probability matters for high moments. The last three CSV columns repeat the test with the [earlier unrestricted odd coefficient](../HDBLAST_PROBE_20261229/correlations.csv) for the same preparations and release duration. Keep the numerator only through $N\le60$. All omitted terms contribute nonnegatively to $L$. For example, the full offset now gives at least 3171.66 in the numerator against about 209.59 in the denominator. Across the twelve cases the smallest lower estimate for $L/R$ is 15.12929, conditional on the recorded moments. The analytic 3.391 bound applies independently whenever the moments exist.

The **det4** column is the determinant of the $P,Q$ Gram matrix at $N=4,E=8$ in the next section. The **p022** column is the input weight for $(x,t,z)=(0,2,2)$.

## A different route to odd counts in the resonant model

Drop all terms changing $E$ as a mathematical comparison. In the [earlier three-state blocks](../HDBLAST_PROBE_20261229/finite.md) at $E=N+4$, even $N\ge4$, the local resonant generator becomes

$$
 \frac{3N^2-5N+2}{2}\mathbf 1+
 \begin{pmatrix}N-7&\sqrt{6(N-3)}&0\\
 \sqrt{6(N-3)}&0&\sqrt{4(N-2)}\\
 0&\sqrt{4(N-2)}&3-N\end{pmatrix}.
$$

Indeed the elastic terms involving level one sum to $3x(x-1)/2+3xt+2xz$. The residual diagonal entries in the earlier $P,M,Q$ basis are $12,7,3$. These follow from the two-body contributions $(S_2^\dagger S_2+2t(t-1))/4$, $\int d_3^{\dagger2}d_3^2/6$ and $\int d_2^\dagger d_3^\dagger d_2d_3$ in average measure. On $M$ the latter contributes six since $d_2 d_3 M=\sqrt6\,(u\cdot b^\dagger)|0\rangle$ up to the spectator ket. The shifted characteristic polynomial is $(s+2)((s+1)^2-N^2)$. **All these blocks now return at area $2\pi$.** The earlier argument using the two incommensurate frequencies of exchange alone no longer applies.

A different block still precludes an exact global return. At $N=4,E=10$ the only triples are $(0,2,2),(1,0,3)$. Write $B=b^\dagger$ as a column and $C=\sum c_\alpha^\dagger T^\alpha$. Contractions of the vector and symmetric traceless tensor exhaust the simultaneous orthogonal singlets. Acting on vacuum, an orthogonal basis is

$$
 U=(B^TB)\operatorname{tr} C^2,\qquad
 V=B^TC^2 B-U/4,\qquad W=a^\dagger\operatorname{tr} C^3 .
$$

Only $U$ is initially populated. Only $W$ has odd $x$. The squared norms are $144,36,54$. In the normalized basis the resonant matrix is

$$
 \begin{pmatrix}10&4&0\\4&8&\sqrt6\\0&\sqrt6&9\end{pmatrix}.
$$

The elastic term $\int d_2^\dagger d_3^\dagger d_2d_3$ sends $U$ to $4(U+2V)$ by the sixth coordinate moment, and $A^\dagger W=3V$. Direct exchange annihilates $U$. The two steps together give conditional odd probability $24\theta^4+O(\theta^6)$.

Subtract $9\mathbf1$. The characteristic polynomial $p(s)=s^3-23s+6$ has three distinct real roots $s_j$ and no rational root. Their two successive gaps have irrational ratio. Otherwise the zero sum would make all roots rational multiples of one scale, whose square and cube would both be nonzero rationals by the other two coefficients. This would make the scale rational.

Up to a common phase the end-to-end amplitude by spectral projection is $4\sqrt6\sum_j e^{-is_j\theta}/p'(s_j)$. In increasing root order the coefficients have signs $+,-,+$ and sum to zero. Cancellation requires all three phases to coincide by equality in the triangle inequality. This is impossible at nonzero area. Every recorded preparation has weight above 0.03 on $U$, so the total odd probability stays strictly positive at every nonzero area **in this resonant model**. At $2\pi$ the conditional odd probability in this block is about 0.28848. This allows arbitrarily close returns and gives no irreversible dynamics.

The recurrence test assumes only the first three complete levels. Additional levels permit other resonances such as $2+3\leftrightarrow1+4$. More importantly, the short-pulse calculation above removes the motivation for assuming resonant averaging solely from weak coupling. A physical test needs the energy source, unmeasured input phases, additional levels and the nonresonant evolution.

## Reproduction

Run **python3 -IB local.py** beside both input CSVs with the earlier **HDBLAST_PROBE_20261229** directory alongside this study. The standard-library calculation uses exact rational arithmetic on the displayed decimal inputs, integer bounds for the square roots and a degree-ten lower Taylor polynomial for the cosine. It checks 27 pair matrix elements and 15 resonant blocks independently in Cartesian creation variables. Between simultaneous singlets the angular integrand is constant, so the code evaluates the normally ordered vertex at $u=(1,0,0,0)$ by differentiating the creation polynomials and contracting with factorial weights. The example at $2\pi$ uses numerical phases after root bisection. The checks do not certify preparation errors or omitted physical modes.
