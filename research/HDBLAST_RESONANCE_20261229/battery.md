# Can a finite energy source reproduce the switch?

[Results](battery.csv) · [Register amplitudes](register.csv) · [Search](battery.py) · [Independent certificates](register_check.py) · [Occupation-basis checks](battery_check.md)

**The answer depends on the coherence of the source.** In the [single populated mode control](triplets.md), an energy-diagonal source cannot detect the squeeze sign through any energy-conserving unitary and subsequent field number measurement. A coherent source can. It can also produce a striking ratio with almost no events.

This is an extra model for that control only. It gives a finite supply of energy and a quantum reference for phase. It prescribes the scattering operator, leaving the mechanism that realizes it open.

## An energy-conserving lift

Measure energy in the unit conformal frequency. A register with nondegenerate spectrum $m=0,\ldots,B$ couples to the field. Let $V_\Delta$ denote the part of the unmodulated [vertex](moments.md) at unit coupling raising free field energy by $\Delta$, with $V_{-\Delta}=V_\Delta^\dagger$. Define

$$
 S_\Delta=\sum_{0\le m,m-\Delta\le B}|m-\Delta\rangle\langle m|,\qquad
 G=\sum_\Delta I(\Delta)V_\Delta\otimes S_\Delta,\qquad U_\lambda=\exp(-i\lambda G).
$$

Here $I$ is the [sextic pulse transform](switching.md), including its phase. The shifts are clipped at the edges and $S_{-\Delta}=S_\Delta^\dagger$. Because $I(-\Delta)=I(\Delta)^*$, the generator is Hermitian and commutes with the sum of the free energies. Each fixed total energy block is finite. Taking the direct sum defines a unitary including inverse transitions, with no external energy added during the operation. The cost of preparing the coherent source is outside the experiment. The spherical symmetry is unchanged.

The imported weights implement a chosen first-order filter. Exponentiating this generator does not reproduce the full time-ordered local dynamics at higher orders. In particular this construction gives no autonomous trajectory, stress tensor or proof that a local shell could implement it by radius 4. A register energy is a conformal level, not a physical energy in GeV.

## What kind of phase is being tested?

Initially only the homogeneous mode is squeezed. Each even Fock component $|2k\rangle$ has free energy $2k$. A sign change of $z=z_1$ multiplies it by $(-1)^k$. If the initial independent register is diagonal in energy, projecting the joint state onto total energy blocks removes all interference between distinct $k$. All energy-conserving dynamics followed by a measurement commuting with the total free energy give exactly the same statistics for the two signs. This statement holds to **all orders**. It need not hold for the original multi-mode input, which has distinct configurations of the same field energy.

For a pure register with amplitudes $c_m$ set missing entries to zero. Let $J_j=I(2j)$ and $D_j$ count ordered allowed triplets as in [the empty higher-mode test](triplets.md). With $U=16\pi^2$ the odd-count coefficient is

$$
 X=\frac{2}{3U^2(1-|z|^2)}
 \sum_{j\ge4}D_j\sum_{p=0}^{B}
 |J_j c_{p+2j}+\bar z J_{j-1}c_{p+2j-2}|^2 .
$$

The two paths end with the same three excited higher modes and the same register energy $p$. Their starting register energies differ by two. Changing $z$ to $-z$ gives $Y$. A common clock shift $z\to e^{2it}z$, $c_m\to e^{-imt}c_m$ leaves both coefficients invariant. At this order no odd event is possible below $B=6$. Caps 6 and 7 allow an event but no interference. The first possible phase dependence occurs at 8. Higher-order processes are outside these particular thresholds.

## Two different energy requirements

Let $(a,b)$ be the external-switch coefficients for this same single populated mode and its sign flip. The first problem requires only $Y/X\ge b/a$, with $X>0$. The second requires **both** $0.9a\le X\le1.1a$ and $0.9b\le Y\le1.1b$ with the same controller, a separate illustrative accuracy criterion. The table gives the minimum bandwidth $B$ in each problem. It does not minimize the mean energy.

| Input | External ratio | Ratio alone | Both coefficients | Both with uniform amplitudes |
|---|---:|---:|---:|---:|
| A original | 5.15 | 8 | 74 | 428 |
| B original | 5.17 | 8 | 78 | 444 |
| A lower | 168.44 | 40 | 532 | 3356 |
| B lower | 173.93 | 40 | 484 | 3030 |
| A middle | 255.89 | 44 | 478 | 2966 |
| B middle | 285.47 | 46 | 372 | 2258 |
| A upper | 496.71 | 48 | 282 | 1508 |
| B upper | 525.12 | 50 | 270 | 1410 |

Reference grid. Uniform means equal real amplitudes on $6,8,\ldots,B$ for even $B$. The ratio caps agree across four grids. Some absolute thresholds shift, for example A lower falls to 500 with 256 levels. The 512-level values here are conditional numerical results.

For B upper the ratio optimizer at 50 gives approximately 595, but the two coefficients are only $1.67\times10^{-7}$ and $9.94\times10^{-5}$. At 270 a different state reaches 110% and 90.4% of the two external coefficients, rounded. Its mean energy is about 225.45. Diluting a state with probability on a dark level can retain its ratio while making the events arbitrarily rare.

## Why smaller registers fail

Absorb the prefactor into $w_j=2D_j/[3U^2(1-|z|^2)]$ and use zero outside the allowed range. Even and odd register levels make independent chains. Use the longer chain $c_{2k}$ with $3\le k\le\lfloor B/2\rfloor$. The other is identical or a principal submatrix. Lower levels have zero response. Expanding $X$ gives a Hermitian tridiagonal form with diagonal and lower diagonal

$$
 d_k=\sum_{j=4}^k w_j|J_j|^2+
 |z|^2\sum_{j=4}^{k+1}w_j|J_{j-1}|^2,\qquad
 f_k=\sum_{j=4}^k w_j\overline{J_j}\bar z J_{j-1}.
$$

For $Y$ reverse the signs of the edges. To maximize $(Y-X)/(Y+X)$, normalize by the positive diagonal and absorb the complex phases by rephasing consecutive basis vectors. The maximum is the top eigenvalue of a real zero-diagonal matrix with edges $|f_k|/\sqrt{d_{k-1}d_k}$. The required contrast is $(b-a)/(b+a)$.

To exclude the rectangle search for a real slope $w$ such that the largest eigenvalue of the form $Y+w X$, including dark states, lies strictly below $0.9 b+w a(0.9\ \text{if}\ w\ge0,\ 1.1\ \text{otherwise})$. The expression in parentheses selects the endpoint minimizing the linear functional. The slope can be negative. At the first feasible cap a top eigenvector for a separately chosen slope gives both required responses. The argument applies to mixed states by linearity of the inequalities.

The [independent check](register_check.py) reads 64 explicit complex witness vectors, sums over final energies, and checks positive pivots for each exclusion at the preceding cap. For the ratio it checks $(b/a)X-Y$ on active levels, and for the rectangle it checks the separating constant times the identity minus the combined form. Nested principal submatrices exclude every smaller cap. Thus the reported brackets do not depend on the efficiency of the slope search. These are floating-point checks, with no claim of interval certification. The smallest active pivot must exceed $10^{-12}$ times the local comparison scale.
