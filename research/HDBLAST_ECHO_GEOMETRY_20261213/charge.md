# Signed energy and pressure on the shell

Let $e,p$ denote the homogeneous shell density and pressure in the [dimensionless shell equations](../HDBLAST_MANY_WAVES_20261213/model.md), excluding the background tension. Use $W=3(e+p)$. In the interval calculations the expressions to evaluate from the scalar and the channel are
$$
 e_0=V+\tfrac12u^2+r,\qquad W_0=3u^2+4r.
$$
The wave and charged contributions, including both finite subtractions, satisfy
$$
 \boxed{-2.2\times10^{-48}<e-e_0<8\times10^{-14},\qquad
 |W-W_0|<9.35\times10^{-11}.}
$$
Thus symmetric allowances of $8\times10^{-14}$ and $1.01\times10^{-10}$ suffice. These are **local** allowances on the actual history. The evolution must already enclose the effects of the charged force on the scalar and of the signed stress on the shell.

## Applicable histories

Use the [finite-channel input and continuation conditions](../HDBLAST_FINITE_CHANNEL_20261213/enclosures.md) from contact, with $m=.08$, $z=1$, $D=2$, $ds=dt/\alpha$, $\alpha=a/a_0$ and $v=\alpha u$. Take the perfect terminations $R=\pm1$, the matched channel $R=0$ or either sign of $|R|\in[.299,.300]\cup[.310,.316]$. Include all transmitted energy. The measurement interval is $1\le s\le4.2$ after contact. All four incident records have ended before $s=.007$.

For $|R|<1$ take a transmitted line with impedance $(1-R)/(1+R)$, with no incoming disturbance, sharing the [same conformal action](../HDBLAST_FINITE_CHANNEL_20261213/channel.md). Let $A(s)=v(s)-R A(s-D)$ with zero prehistory. Continuity of displacement and of the tension times spatial slope gives transmitted amplitude $1+R$ and hence transmitted power fraction $1-R^2$. The total conformal energy and force are
$$
 E=\int_{s-D}^s A(q)^2dq+(1-R^2)\int_0^{(s-D)_+} A(q)^2dq,
 \qquad h=\alpha^{-4}[v(s)-2R A(s-D)] .
$$
The formula follows by adding the outgoing energy on the most recent half trip, the reflected fraction on the preceding half trip and the transmitted fraction up to $s-D/2$. It also holds for either perfect end. The metric variation of each segment gives $r=E/\alpha^4\ge0$ and channel pressure $r/3$ in total. Differentiating gives $E_s=A(s)^2-R^2 A(s-D)^2=\alpha^4 h v$, so $\dot r+4Hr=hu$. The scalar has the opposite work term.

Use a contracting prefix ending by $s=4.2$, with $.94\le\alpha\le1$, $-.03\le H\le0$, $|u|\le.2$, $V\ge0$, $|V_\phi|\le17$, $\int |V_\phi|dt\le15.5$ and $e_0+r_+\le.02$ for the positive wave density $r_+$ below. The [wave proof](../HDBLAST_FINITE_CHANNEL_20261213/waves.md) applies to its stated one-mode and two-mode data, including both curl signs, the seed and covariance bounds, and the fixed cutoff ranges. To check its force condition, write $h_m=h-\alpha^{-3}u$. At most two delayed copies of $v$ contribute. Each has amplitude at most $.2$ before the factor of two in the force. Even with a proper force discrepancy of $10^{-6}$,
$$
 \int_0^t \alpha |h_m|\,dt'
 \le\frac{2(.2)[(4.2-2)+(4.2-4)]}{.94^2}+4.2\times10^{-6}<1.09 .
$$
The sum with the potential integral is below $18.8$. For the exact lines the discrepancy vanishes. For a perfect end it can also cover the [two oscillator prescriptions](../HDBLAST_FINITE_CHANNEL_20261213/cutoff.md) with $N\ge10^{13}$ using their own energies and the simultaneous prefix argument. No finite oscillator estimate for a partially reflecting junction is needed here.

## Stress including the subtractions

Write $D_c$ for the nonnegative Dirac excitation, $M_c$ for its signed mass derivative and $x,y$ for the magnetic and electric mode vectors. In the [finite local charged model](../HDBLAST_MANY_WAVES_20261213/model.md) the fixed electric subtraction is included already in
$$
 Q_+=D_c+\tfrac12\bigl(|x|^2+(1-Z_E)|y|^2\bigr),\qquad
 r_+=\epsilon Q_+/\alpha^4,\qquad
 \mathcal T_+=\epsilon M_c/\alpha^3 .
$$
For $0\le Z_E,Z_m\le.04$ put $\xi=3\epsilon Z_m\mu^2/(4\lambda^2)$. The [signed density and trace](../HDBLAST_INITIAL_STATE_20261213/logshell.md) of this sector are
$$
 \widetilde r=r_+-\xi H^2,\qquad
 \widetilde{\mathcal T}=\mathcal T_+-2\xi(\dot H+2H^2).
$$
Since the trace convention is density minus three times pressure,
$$
 \begin{aligned}
 e&=e_0+\widetilde r,\\
 p&=\tfrac12u^2-V+\tfrac13 r+\tfrac13(\widetilde r-\widetilde{\mathcal T}),\\
 W&=W_0+4\widetilde r-\widetilde{\mathcal T}
   =W_0+4r_+-\mathcal T_++2\xi\dot H .
 \end{aligned}
$$
The two signed terms proportional to $\xi H^2$ cancel in $W$. Positive auxiliary energy alone gives no sign for the charge correction to $W$.

The wave bound gives $Q_+<3.05\times10^{11}$ and $|\dot H|<1300$ on the stated prefixes. Use $|M_c|\le.028 K\sqrt{D_c}$, $K\le2.5\times10^{10}$, $\epsilon<2.001\times10^{-25}$, $\mu<.28612$ and $\lambda>452540941$. Thus
$$
 \begin{aligned}
 0\le r_+ &\le \epsilon Q_+/.94^4 < 8\times10^{-14},\\
 |\mathcal T_+| &\le .028\epsilon K\sqrt{Q_+}/.94^3,\\
 \xi H^2 &<2.2\times10^{-48},\qquad 2\xi(|\dot H|+2H^2)<7\times10^{-42}.
 \end{aligned}
$$
These imply $|\widetilde{\mathcal T}|<9.32\times10^{-11}$ and a pressure correction below $3.11\times10^{-11}$ in absolute value. For the sharper bound on $W$ use $4\epsilon Q_+/.94^4+.028\epsilon K\sqrt{Q_+}/.94^3+7\times10^{-42}$ before rounding. The [rational checker](charge.py) replays the wave estimates and verifies the margins.

## Regularity after the incident cutoff

Use $B=1+e-H$ here, reserving this letter for the shell geometry. Let $M_g$ be the gap mass, $L=a^{-2}$, $P_r=(b_su)^2$ the continuing reflected power and $\Delta=H^2+L-e(2+e)-M_g/a^4$ the constant constraint residual. For an exact metric matching take $\Delta=0$. The following estimates allow $|\Delta|<10^{-17}$ for the algebraic bounds. With no incoming flux,
$$
 \dot e=-P_r-HW,\qquad
 \dot H=-L-2H^2+2e(2+e)+2\Delta-(1+e)W-P_r,\qquad
 \dot M_g=2a^4 B P_r .
$$
In the rate equation the implicit $\dot H$ moves to the left with coefficient $1+2\xi(1+e)\ge1$. The charged covariance evolves unitarily at fixed finite momentum cutoff with mass $\mu\alpha>0$. Bounded continuous coefficients in time and a finite integration domain make the integrated currents, excitation and mass term continuous by dominated convergence. The delayed force is continuous because the velocity is continuous and starts at zero. A delayed image of an input jump can affect higher derivatives. Both perfect-end finite prescriptions have continuous oscillator variables, with positive inertia in the version with a boundary kinetic term.

Consequently $u,H,e,M_g$ are continuously differentiable on the measurement interval and $a$ is twice continuously differentiable. These properties concern the physical histories enclosed by the intervals. Arbitrary independent errors inside interval boxes need not have that regularity. In particular $B$ is absolutely continuous and its derivative has no reflected power term,
$$
 \dot B=L+2(e-H)^2+B(u^2-4V-\widetilde{\mathcal T})-2\Delta,\qquad
 -.04<\dot B<.10.
$$
This follows from $W=4e+u^2-4V-\widetilde{\mathcal T}$. The bounds on $e,H$ and $4.699<a_0<4.7$ give
$$
 a>4.4,\qquad .99999<B\le1.05,\qquad 1+e+H>.9699,\qquad
 .00486<M_g/a^4<.0522 .
$$
In particular $1+a^2-M_g/a^2=a^2[(1+e)^2-H^2+\Delta]>.99909a^2$. A clock satisfying $d\tau/dt=1/(aB)$ has derivative greater than $.20$, so reparametrizing the mass by that clock preserves continuous differentiability. These lower bounds concern the shell and its clock. An extension into the bulk requires a separate metric argument.

In particular, the reflected power is continuously differentiable after cutoff because the coupling is smooth and the velocity is continuously differentiable. The exact mass law in [the metric construction](gr.md) makes the mass twice continuously differentiable, as is the strictly increasing clock. The resulting mass function of advanced time satisfies the leading regularity requirement of [the local arrival theorem](local.md). Higher smoothness at delayed joins is a separate assumption.
