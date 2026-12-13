# Two active waves can pass the long-time test together

Use the [one-wave shell assumptions](waves.md), including the charged preparation range, scalar damping into radiation, incident amplitudes, sign of contraction and restrictions on the gravitational state. Keep **two** of the profiles below and include the quantum feedback on both. The squared norm of the total seed is at most $10^{-35}$, with arbitrary signs and split, and both electric coefficients start at zero. Take $10^9\le K\le2.5\times10^{10}$. These are finite model estimates with local charged evolution.

For the .03 and .055 rows use $|V_\phi|\le17$. For the extension to seven units assume in addition $|V_\phi|\le.02$ after .03 on the prefix of interest. The separate nine-unit row allows $|V_\phi|\le.032$ after .03. These conditions apply, for example, to a field that has passed the crest and remains on a sufficiently shallow descending part of its potential. They must be checked using the scalar dynamics. The first two rows are independent of that later slope restriction.

| Through proper time | Each impulse magnitude | $Q_+$ | $\lvert\widetilde r\rvert$ | $\lvert\widetilde{\mathcal T}\rvert$ | $\lvert f\rvert$ | $\lvert\int f\,dt\rvert$ |
|---|---:|---:|---:|---:|---:|---:|
| .03 | $700000$ | $1.2\times10^5$ | $3.1\times10^{-20}$ | $6\times10^{-14}$ | $4\times10^{-15}$ | $10^{-20}$ |
| .055 | $1400000$ | $6\times10^5$ | $1.6\times10^{-19}$ | $1.4\times10^{-13}$ | $2\times10^{-14}$ | $4\times10^{-20}$ |
| 7 | $3\times10^8$ | $2.2\times10^{10}$ | $5.7\times10^{-15}$ | $2.6\times10^{-11}$ | $7\times10^{-10}$ | $1.5\times10^{-15}$ |
| 9 | $3\times10^8$ | $2.2\times10^{10}$ | $5.7\times10^{-15}$ | $2.6\times10^{-11}$ | $7\times10^{-10}$ | $1.5\times10^{-15}$ |

These are strict upper bounds up to the indicated deadline or the end of the prefix, whichever comes first. The same ceilings apply to $r_+$ and $|\mathcal T_+|$ respectively. The last column holds on every subinterval. Strong amplification of a tiny initial field can coexist with these small absolute effects on the scalar. These bounds leave the shapes of the electric pulses open.

## Geometry and helicities

On the unit three-sphere define $\theta=z_1dz_2-z_2dz_1$. Choose $N_1,N_2$ independently from $9,10,11,12$. Use the two real forms
$$
 P_i=\sqrt{N_i-1}\operatorname{Re}(z_i^{N_i-2}\theta),\qquad i=1,2,
$$
identifying one-forms with vectors. Each has positive curl index $N_i$ by the [holomorphic construction](../HDBLAST_MANY_WAVES_20261213/profiles.md). Independently for either form one can replace it by its pullback under the reflection $\mathcal R(z_1,z_2)=(\bar z_1,z_2)$. This is an orientation-reversing isometry of the sphere. Its pullback commutes with $d$ and anticommutes with the Hodge star, reversing the sign of curl. It preserves the magnitudes at each position since they depend only on $|z_i|$.

With normalized volume, $h=|z_1|^2$ is uniform on $[0,1]$ and $|z_2|^2=1-h$. The mean of $|P_i|^2=(N_i-1)|z_i|^{2(N_i-2)}$ is one. If the signed indices differ, orthogonality follows from the symmetry of curl under integration by parts on the closed sphere. If the signed indices agree, the two original monomials are orthogonal by the independent phases of $z_1,z_2$ and the pointwise inner product formula $\operatorname{Re}(P\bar Q)$ for coefficients of $\theta$. A common reflection preserves this orthogonality. This covers, for example, simultaneous positive modes 10 and 12 or modes of opposite signs.

## Upper comparison

Write $A'=y$, $x=x_0+cA$ with diagonal signed frequencies $c_i$. Let $S$ be the tabulated bound on $Q_+$ and $R$ the limit on each impulse. Stop also at a first $Q_+=S$ or a first $|A_i|=R$. The primitive of $x\cdot y$ is $W=x_0\cdot A+A\cdot cA/2$. The two quadratic terms have individual ranges at most $c_*R^2/2$ even when their signs differ. Consequently
$$
 |x|\le X+\sqrt2\,c_*R,\qquad
 \operatorname{range}(W)\le2\sqrt2 X R+c_*R^2 ,
$$
with $X=3.17\times10^{-18}$ and $c_*=5.65\times10^{-9}$. Use these in the [scalar impulse and energy comparisons](waves.md). The one-sided variations now satisfy, with $t_*$ the proper deadline and $L_*$ an upper bound for $\int|V_\phi|dt$ on the prefix,
$$
 V_\pm g\ \le\
 \frac B\lambda\left[2(151)(.009)+L_*+t_*(.012+\sup |f|)\right]<J .
$$
Use $L_*=17t_*$ in the first two rows, $L_*=17(.03)+.02(7-.03)$ in the third and $L_*=17(.03)+.032(9-.03)$ in the fourth. The four values of $J$ are 38, 43, 40 and 42. The integrated mass bound is unchanged, since orthonormality gives $\langle|\sum_i P_i y_i|^2\rangle=|y|^2$. The [checks](pair.py) yield $Q_+<S$ and the scalar forcing, density and trace bounds.

## Testing an impulse at a pole

Suppose $|A_i|=R$ is reached. The total local impulse $F=\sum_j P_j A_j$ satisfies $|F|\le\sqrt{11}R$ everywhere, since $h^{(N_1-2)/2}+(1-h)^{(N_2-2)/2}\le1$. Use only the cap $|z_i|^2\ge1-w$ of normalized volume $w$. Choose the longitudinal direction of $P_i$ with the sign of $A_i$ at the proposed hit. At all earlier times the perpendicular component comes solely from the other mode. Its magnitude obeys
$$
 |F_\perp|\le\sqrt{11}\,w^{7/2}R<\beta .
$$
At the hit the longitudinal projection is at least $\sqrt8(1-w)^5 R-\beta>\gamma$. All cylinders with longitudinal lengths bounded by $\sqrt{11}R$ and transverse radius $U=3$ fit in the momentum ball.

| Proper deadline | Conformal ceiling $T_*$ | $w$ | $\beta$ | $\gamma$ | Integrated gain exceeds |
|---|---:|---:|---:|---:|---:|
| .03 | $15000000$ | .007 | .067 | $1910000$ | $190000$ |
| .055 | $27000000$ | .006 | .078 | $3840000$ | $900000$ |
| 7 | $3.4\times10^9$ | .0014 | .103 | $8.4\times10^8$ | $3.9\times10^{10}$ |
| 9 | $4.34\times10^9$ | .0014 | .103 | $8.4\times10^8$ | $2.21\times10^{10}$ |

Apply the [two-spin scattering estimate](../HDBLAST_PAIR_SOURCE_20261213/cone.md) with $\delta=.003$, $\rho=1-2\delta$. The cross term linear in transverse momentum cancels upon azimuthal averaging in the logarithmic bound. Thus $\mu^2+\beta^2$ can replace $\mu^2$ in the single-wave gain exponent, regardless of how the transverse vector changes direction. With the transverse disk factor bounded below by $.999$, the remaining gain increases with longitudinal magnitude. A lower bound on integrated gain and an upper bound on squared endpoint error are
$$
 G=\frac{.999w q^2\rho^2\gamma^3}{2\pi^3\mathrm e T_*}
 e^{-\pi T_*(\mu^2+\beta^2)/(\rho\gamma)},\qquad
 E=\frac{w q^2 U^2[\mu^2+(U+\beta)^2]}{4\pi^2\delta}<1 .
$$
The covariance allowance remains below $4\times10^{-9}$ in the amplitude norm. Accordingly $\sqrt D>\sqrt G-2>\sqrt S$ at the hit, a contradiction. This proof uses only the cap for whichever impulse reaches its limit first. There is no restriction on field alignment on the rest of the sphere. Additional active profiles might contribute appreciable transverse impulse on both caps and would need their own test.
