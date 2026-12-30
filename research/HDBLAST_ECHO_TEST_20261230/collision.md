# Can resonant collisions change the lowest count in time?

[Inputs and expansion window](thermal.md) · [Results](collision.csv) · [Check](collision.py) · [Earlier pair projector](../HDBLAST_RESONANCE_20261229/projector.md)

**At unit coupling, neither of two trial collision laws can bring the lowest oscillator’s odd probability within 0.10 of the thermal value.** This holds for all 15 releases, even allowing the entire conditional expansion window after readout. The first law retains only the conversion $1+3\leftrightarrow2+2$. The second includes every resonant two-body channel on the four levels. The upper bounds use mean counts, allowing unknown correlations and arbitrarily high occupations.

| Pilot drive | Required odd probability | Single channel upper bound | Full resonant upper bound |
|---|---:|---:|---:|
| Off | 0.28439 | 0.04691 | 0.20332 |
| Centered | 0.24128 | 0.02579 | 0.10634 |
| Offset | 0.29186 | 0.05282 | 0.22796 |

Required probabilities are rounded down and upper bounds up. Across all grids a necessary coupling magnitude exceeds **16.13** in the single channel and **1.62** in the full resonant model. The comparison is row by row. The minimum required probability and maximum upper bound can come from different preparations.

## Two specified interaction-picture models

Start each test at **readAt** with the pump decoupled, and put $H_{\rm int}=\lambda h/(16\pi^2)$ for constant real $\lambda$. Use [the same normalization as the earlier resonant study](../HDBLAST_RESONANCE_20261229/block.md), with $\Omega=2\pi^2$. Define $t=|\lambda|\Delta\eta/(16\pi^2)$. Both choices of $h$ commute with free energy. This is a conditional continuation using the same clock bound as the [thermal test](thermal.md). It assumes the expanding junction retains nonnegative mass and matter density above tension. We have no self-consistent stress calculation for a new interaction or derivation that the resonant approximation holds over this short interval.

For the single channel write $a,b_i,y_\alpha$ for annihilators at levels 1, 2 and 3. The four $b_i$ transform as a vector and the nine $y_\alpha$ as symmetric traceless tensors in an orthonormal real matrix basis $E^\alpha$. With $D_\alpha=\sum_{ij} E^\alpha_{ij}b_i b_j$, take

$$
 h_{13}=F+F^\dagger,\qquad F=\tfrac13 a\sum_\alpha y_\alpha D_\alpha^\dagger.
$$

The contraction is $SO(4)$ invariant. The factor $1/3$ follows from the four-coordinate angular moment on the unit sphere. This isolated term is a controlled conversion with no diagonal shifts. It has unitary dynamics by direct sum over finite count sectors. In isolation it need not give a stable ground state across counts.

For example, with four active particles and energy eight, the three [normalized singlets](../HDBLAST_RESONANCE_20261229/block.md) have occupations $U=(2,0,2)$, $V=(1,2,1)$ and $W=(0,4,0)$. The conversion couples $U,V$ with $g=\sqrt{8/9}$ and $V,W$ with $j=\sqrt{2/3}$. Starting from $uU+wW$ of unit norm gives exactly

$$
 \Pr(V)=|gu+jw|^2\frac{\sin^2(t\sqrt{g^2+j^2})}{g^2+j^2}.
$$

One superposition reaches unit odd probability. The orthogonal superposition never leaves the even subspace. The bounds below allow either interference sign.

## A bound independent of the count distribution

Decompose the initial state by a conserved count $C$, retaining a purifying pump if needed. The odd projector commutes with $C$ and starts empty in every sector. If the unit initial vector $v$ in that sector has $\|(h-dI)v\|\le L$ for some real $d$, its probability to reach the odd subspace is at most

$$
 f(tL)=\sin^2(\min(\pi/2,tL))\le\min((tL)^2,K\sqrt{tL}),\qquad K=5/6.
$$

Indeed the odd subspace is orthogonal to $v$. The angle from $v$ grows at most at rate $L$ after removing the scalar phase, since the speed of that phase-adjusted orbit is constant. For $x\ge K^{-2}$ the square-root bound is trivial. For smaller $x$, $\sin x\le x(1-cx^2)$ with $c=1/6-K^{-4}/120$ by the alternating Taylor series. Then $x^{3/2}(1-cx^2)^2$ peaks in this interval at $x^2=3/(11c)$ with value below $K$.

For $h_{13}$ take $C=N_1+N_2+N_3$. In the input radial sector, a fixed occupation triple $(m,n,p)$ of even integers gives

$$
 \|Fv\|^2=mp(n+4)(n+6)/108,\qquad
 \|F^\dagger v\|^2=(m+1)(p+9)n(n-2)/108 .
$$

To see the angular factors, sum $D_\alpha^\dagger D_\alpha$ on the radial vector. This gives $n(n-1)-n(n+2)/4$ by removing the trace pair. For the reverse order it gives $(n+4)(n+5)-(n+2)(n+4)/4$. The level-three contraction supplies $p/9$ or $(p+9)/9$ per component, and the vertex contributes $1/9$. Within each direction distinct input triples have orthogonal outputs. Consequently a superposition obeys the largest forward norm plus the largest reverse norm by the triangle inequality. Applying the arithmetic–geometric mean inequality twice gives

$$
 \|Fv\|\le(C+5)^2/(8\sqrt{108}),\qquad
 \|F^\dagger v\|\le(C+10)^2/(8\sqrt{108}).
$$

Thus $L=A(C+10)^2$ suffices with $A=1/(4\sqrt{108})$. Only the initial vector needs to be radial. Counts zero and two have zero transition strength. For $C\ge4$, the function $(C+10)^4/C$ increases and $(C+10)/C$ decreases. Dividing the two envelopes of $f$ by $C$ and taking their intersection at $C_*=K^{1/3}/\sqrt{At}-10$ therefore yields

$$
 \Pr(N_1\text{ odd})\le K^{4/3}\langle C\rangle/C_*,\qquad C_*\ge4.
$$

For the full quartic take $C=N_1+N_2+N_3+N_4$ and

$$
 h=\tfrac12\sum_{n_i+n_j=n_k+n_l}\left(\int f_i f_j f_k f_l\,d\mu\right)
 a_i^\dagger a_j^\dagger a_k a_l,
 \quad f_i=\sqrt{\Omega/n_i}\,Y_i,\quad d\mu=dV/\Omega .
$$

Here $Y_i$ are volume-orthonormal real harmonics. The [pair projector argument](../HDBLAST_RESONANCE_20261229/projector.md) gives $0\le h\le C(C-1)I/2$. Subtract the midpoint $d=C(C-1)/4$, so $L=d$ suffices. The square-root envelope directly gives

$$
 \Pr(N_1\text{ odd})\le K\langle C\rangle\sqrt t/2.
$$

These are two upper bounds on different evolutions. Their relative size cannot establish which interaction produces more odd counts. Both are necessary tests of one observable. They give no positive lower bound on thermalization.

## Checks

Run **python3 -IB thermal.py** followed by **python3 -IB collision.py**, adding **--write** to the latter to regenerate its table. The standard-library calculation reconstructs each mean count as $n(P+n^2Q-n)/2$ from [the saved moments](../HDBLAST_SUPPLY_20261230/moments.csv). For each run it uses the largest allowed time and solves both bounds at the required probability $1/(1+e^\beta)-0.10$. All intersections used have $C_*>4$. It checks the Taylor constant by rational arithmetic, the three-state solution by matrix series, and sample count inequalities independently. The derivation covers every count. Numerical comparisons inherit the uncertainties of the saved finite launch. Extrapolation to large coupling, a full nonresonant interaction or a different state requires separate analysis.
