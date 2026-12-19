# The greatest instantaneous flux available at a chosen late age

[Study](README.md) · [Schedule comparison](radial.md) · [Calculation](bounds.py) · [Independent integration](independent.py)

**Result in the spherical model.** After the common early history, holding the source off and restoring the maximum allowed power on the ray of interest gives the highest instantaneous flux at the receiver. It also leaves the **least** stored radiation at that event. The ratio of that flux to the uninterrupted maximum-power history grows with the chosen age. Its limiting value is about 1.206125. Both absolute fluxes tend to zero.

This is an optimization over spherical histories with variable surface pressure. The source is stationary at radius 1.8. The setup, boundary conditions, admissible pressures, variables and clock conventions are given in [the comparison calculation](radial.md). At the receiver use proper age $\tau$ since first light. All histories run at their maximum until the reception of the emission label $u_*=0.504909407\ldots$. This event has $\tau_* \simeq 2.237743$ and wall radius $a_*\simeq7.472067$. Only schedules after this event are varied. The angular experiment with a strictly stiff source elsewhere in the study has different assumptions.

## The optimizing schedule

Fix $\tau_f>\tau_*$. Use $\alpha(\tau)$ for the fraction of maximum power on each arriving ray. This reparametrization is feasible since the relation $\dot u=bz/x>0$ between clocks can be integrated on each history. The source can be programmed in advance. No additional return communication is required.

Consider any pair of schedules ordered at equal wall ages, $0\le\alpha_2(\tau)\le\alpha_1(\tau)\le1$ until the comparison. The [cooperative system](radial.md) in $(\log a,x,-\xi)$ continues to order the two states. Use $\alpha_1$ in the state Jacobian and add the nonnegative forcing $(\alpha_1-\alpha_2)z_2/x_2$ to the final equation. With $r=\log(a_2/a_1),\ p=x_2-x_1,\ m=\xi_1-\xi_2$ one has
$$
 r,p,m\ge0,\qquad
 \dot m=\alpha_1 z_1/x_1-\alpha_2 z_2/x_2\ge0,\qquad
 r+p\le0.00105m.
$$
The bounds are uniform because $b$ is nondecreasing and both start from the same late state. The comoving yield comparison by parts uses only $\dot\mu_1\le0$ and $\dot x_2>0$. Thus the smaller schedule also gives lower $Y$ and $\mathscr R$ if the schedules differ on a set of positive duration.

At fixed state the flux $Q=\alpha L(\mu)z^5/(2x^2)$ increases with the instantaneous setting. For any two ordered histories, evaluating both instantaneous caps gives
$$
 \log\frac{Q_{2,\rm cap}}{Q_{1,\rm cap}}
 \ge 0.25m-5r-2p/1.588\ >\ 0.244m\quad (m>0).
$$
Compare an arbitrary history to the one that has been off since $\tau_*$. The latter therefore attains the largest **right-hand flux** if it switches fully on at $\tau_f$. Its state is still that of the off history by continuity. It simultaneously minimizes both yield and density. Full power throughout maximizes stored density. A different switch is needed for every target age.

For piecewise controls take the flux immediately to the right of a jump. With continuous control and no fixed slew bound the same value is a supremum, approached by narrowing the turn-on and turn-off ramps. Continuous dependence follows from the bounded, locally Lipschitz state equations over any fixed finite interval and the vanishing integrated control error. The [finite exposure calculation](exposure.md) treats a separate integral objective with free switches or a limited ramp rate in receiver time.

## The envelope increases relative to uninterrupted emission

Let 1 denote continuous maximum power and 2 the off trajectory, with the cap evaluated on that state at each candidate target. Put $F=Q_{2,\rm cap}/Q_1$. All derivatives of branch 2 below follow the **off** trajectory. Since $\mu_2$ is constant,
$$
 \frac{d\log F}{d\tau}=L_\mu(\mu_1)\frac{z_1}{x_1}
 -5(H_2-H_1)-2\left(\frac{\dot x_2}{x_2}-\frac{\dot x_1}{x_1}\right).
$$
Here $z=1/a$ and $H=\dot a/a$. The bounds in the comparison calculation give
$$
 m\le\frac{0.134}{1.588(0.463)},\qquad r\le0.00105m<0.0002,\qquad
 \dot p\le-4(0.463)p+0.0004 z_1^2 .
$$
Indeed $z_1^2-z_2^2\le2rz_1^2$. Since $H_1<x_1-B<0.719$ apart from possible equality in the first inequality at zero density, $z_1(s)^2\le z_1(\tau)^2 e^{2(0.719)(\tau-s)}$ for $s\le\tau$. Integrating the differential inequality from $p(\tau_*)=0$ gives $p<0.001 z_1^2$. Also
$$
 0<H_2-H_1=p+\mathscr R_1-\mathscr R_2
 \le0.001 z_1^2+\frac{10z_1^4}{2(1.588)},\qquad
 \frac{\dot x_2}{x_2}-\frac{\dot x_1}{x_1}\le\frac{0.0004z_1^2}{1.588}.
$$
The final inequality uses $\dot x_1>0$ and drops the negative term in $\dot p$. Substitution yields $d\log F/d\tau>0.096z_1>0$. The [rational checks](bounds.py) verify the margins, including at $z_1=0.134$. Conversely $d\log(\mathscr R_2/\mathscr R_1)/d\tau=-4(H_2-H_1)-\dot Y_1/Y_1<0$.

## Evaluating the sharp limit

Both solutions approach $H=h=\sqrt{17/64}$ and $x=B+h$. At equal age,
$$
 C_i(z)=\int_z^{z_*}\frac{H_i(w)-h}{w H_i(w)}\,dw,\qquad
 h(\tau-\tau_*)=\log(z_*/z_i)-C_i(z_i),\qquad
 r=C_2(z_2)-C_1(z_1).
$$
The integrands are regular at zero since $H_i-h=O(z_i^2)$. Hence the supremum over all late ages is the finite number
$$
 \boxed{F_\infty=\frac{L(\mu_*)}{L(\mu_{1,\infty})}
       \exp[-5(C_2(0)-C_1(0))]} .
$$
At any finite age the ratio is strictly below this value. This is a relative gain over a decaying reference and does not imply sustained input. The absolute flux scales as $z^5$ and the density as $z^4$ on each limiting branch.

| Uninterrupted emission label | Receiver age | Highest flux ratio | Lowest density ratio |
|---:|---:|---:|---:|
| 0.60 | 3.06037 | 1.031994 | 0.844433 |
| 0.65 | 3.67142 | 1.063123 | 0.784080 |
| 0.70 | 4.54979 | 1.104599 | 0.734225 |
| 0.75 | 6.16092 | 1.157015 | 0.692653 |
| Limiting label | Infinite | 1.206125 | 0.664832 |

The proof establishes the optimizing history, monotonicity and limit formula. The decimals are numerical estimates. [bounds.py](bounds.py) integrates the saturated history in emitter proper time and applies Simpson quadrature to the off branch. The regularized clock gives $r_\infty\simeq1.86657295\times10^{-5}$. A [separate calculation](independent.py) checks the ratios with different integration variables. Neither method assumes that a gravitational wave can switch a stiff source off. The freedom to change the pressure is essential.
