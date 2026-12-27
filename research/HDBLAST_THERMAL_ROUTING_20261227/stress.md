# How strongly does the result depend on the pressure law?

[Study](README.md) · [Two-port proof](beam.md) · [Rational checks](stress.py) · [Reversal bound](reverse.py)

**The orientation test survives a range of stresses, including zero pressure from the stored energy.** In this sensitivity calculation the forward reciprocal filter still fits at every frozen age from 0.10001 to 0.52. The reversed device still fails with every nonzero degree active. This calculation concerns stress in the source. It does not model the mechanical construction of the filter.

## Allow a separate apparatus

Use the same total density $\Sigma$, emitted power $J$, prescribed normal force $J(1-d)$ and $V_*=KJd$ as in the beam calculation. Assign the radiation inventory $B$ an effective isotropic surface pressure $p_B=wB$. Give an apparatus energy $H$ its own pressure $p_H=vH$. Consider the following ranges, chosen as a stress test,
$$
 -0.10\le w\le0.45,\qquad 0\le v\le1,\qquad 0\le H/J\le0.000005 .
$$
Here $w$ denotes an equation of state coefficient. The source is at full power. The parameters are fixed at each age, independent of the trial inventory and width. Internal normal momentum is balanced. There is no new external flux. Material and work pressures remain $U$ and $-V$. Summing the densities and imposing the same junction pressure $\Sigma-2V_*$ gives
$$
 V=V_*-\tfrac12[(1-w)B+(1-v)H],\qquad
 U=\Sigma-V_*-\tfrac12[(1+w)B+(1+v)H].
$$
The apparatus is included within $\Sigma$. Its energy comes at the expense of the other components. We assume no additional noise, port loading or change of scattering response.

## Forward orientation

Take the smaller trial interval $0\le B/J\le0.000142$. The reserve condition is
$$
 \frac{(1-w)B+(1-v)H}{2J}\le Kd-R/J .
$$
The left side is at most 0.0000806. The right side exceeds $0.00024347/3$. With $J/\Sigma<1.7$, $K<0.220$ and $d<0.0013$ the modified $U/\Sigma$ still exceeds 0.9985. The temperature and moment bounds therefore apply unchanged.

To close the smaller interval we tighten the all-degree estimate. At $Q/f=1.16$, $2d_{\rm out}/f^{2/3}<1.105(0.648)/1.024<0.7023$. The unique moment-matching width is thus above $1.16f$. This gives $\beta<0.83688$, $a=(1-\beta)^{1/24}>0.927$ and $M>95000$ by the same expression for $M^3$ as in the beam proof.

For every even $0\le k\le22$ the coefficient multiplying $c_k$ in $\omega_c E_{\rm fwd}/\beta$ after clearing the denominator is
$$
 R_k(a)=\frac{\sum_{i=0}^k a^i}{\sum_{i=0}^{23}a^i}\le R_k(0.927).
$$
It decreases with $a$ since every power in the omitted tail has higher exponent than every power in the numerator. On $u\ge1$ use $\phi(1/u)=u^2\phi(u)$ from the conjugate pole pairs on the unit circle. Thus $\int_1^\infty\phi=3\pi<9.43$. Repeating the low-frequency integral with the sharper coefficients gives
$$
 \frac{B_{\rm calc}}J \le \frac{3(6.50)}{24.88(1.024)}
 \left[\frac{c_0R_0(0.927)e^2(1410000)}{2(95000)^2}
 +\frac{9.43+3.4c_2R_2(0.927)+\sum_{k=4,6,\ldots,22} c_kR_k(0.927)/(k-2)}
 {1020000}\right]<0.000140 .
$$
Here $e=1.8$. This is strictly inside the new trial interval. Continuity gives a self-consistent forward solution with the stated reserve for every allowed choice of $w,v,H$.

## Reversed orientation

Allow any inventory consistent with the reserve. Dropping the nonnegative apparatus charge and $R/J$ gives
$$
 B/J\le2Kd/(1-w)<0.00104,\qquad
 U/\Sigma>1-1.7[0.220(0.0013)+0.725(0.00104)+0.000005]>0.998 .
$$
That temperature bound is sufficient for the [all-age reversal calculation](beam.md) with $1.06f\le Q\le1.40f$. It requires $B/J>0.00107$, a contradiction. We make no claim outside the tested parameter ranges. Anisotropic stresses, support forces, dissipation and the work of reconfiguring a real device require separate calculations.

Run **python3 -IB stress.py** for the extra numerical inequalities. The earlier 176 upper bound in the illustrated report remains valid under its original assumptions. The new 140 upper bound uses a tighter estimate for the same forward filter.
