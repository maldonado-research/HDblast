# A reciprocal pulse can accelerate the shell and leave very little radiation

[Equations and checks](drive.py) · [Results](drive.csv) · [Pulse energy bound](passivity.md)

**Both reciprocal examples give more than 79 accelerated e-folds. Wall radiation accounts for only about 0.64% of the expansion constraint at the cut.** Energy leaves through the bulk port even after the incident pulse ends. In particular, when the scalar rolls back down its potential, its larger damping channel sends the released energy into the bulk.

| Destination of bulk port output | Hot lag $h$ | Accelerated e-folds | Cut time | $2r/\mathcal E$ | $U/\mathcal E$ |
|---|---:|---:|---:|---:|---:|
| Local dump (control) | 0 | 62.66298 | 274.105 | .999975 | $<10^{-108}$ |
| Bulk | 0 | 79.28274 | 333.194 | .006341 | .993659 |
| Bulk | .00343 | 79.27470 | 333.165 | .006360 | .993640 |

The cut is the first downward crossing of $H=.01$. We count the connected increase in $N$ where $\ddot R/R>0$. Each run has one such interval. In the reciprocal runs the pulse ends near $t=2.6115$, the scalar turns at $\phi\simeq.14688$ near $t=3.205$, and the shell keeps expanding through the cut. Neither reciprocal run reaches the earlier 99% wall radiation criterion. The small omitted terms in the two shares include $\rho^2/\mathcal E$.

## Prescribing the local input

Keep the [previous pulse law](../HDBLAST_COUPLING_20270101/response.md) in wall proper time, in units of the bulk length. Use identical faces and tuned tension. Write $R=2e^N$, $z=1/R$, $\dot N=H$, $S=1+\rho$. Start with $N=0$, $H=.5$, $U=.5$, $m_{\rm src}=8$ and all other dynamical variables zero. Set

$$
 e=1.8,\quad a=\sqrt{1+e^2},\quad b=\sqrt{a^2-m_{\rm src}/e^2},\qquad
 d=\max(0,\min(1,w/.02,(.8-w)/.02)),
$$
$$
 \mathcal P=.96(2eb^2)(a-b)(4b-2a+1/a)\sin^2(\pi d/2),
 \qquad \dot w=\frac z{S+H},\qquad \dot m_{\rm src}=-\mathcal P\dot w,\qquad
 l=\frac{\sqrt{\mathcal P z^5/2}}{S+H}.
$$

Here $w,m_{\rm src}$ generate a prescribed incident signal. The total gravitational mass at the shell is $U R^4$. In a bulk with counterpropagating streams, the redshift connecting a distant emitter to the wall could change. We have no derivation of this incident law from such a geometry. Outgoing waves never re-enter in this experiment. There is no incident heat noise or separate thermal leakage.

## What becomes of the outgoing wave?

Use the [two reciprocal lines](../HDBLAST_RETURNS_20270101/opacity.md) at normal incidence with $\gamma=10$, $\Gamma=.05$, $\tau=.00343$, $h=0$ or $\tau$, and $V=.039\tanh^2(\phi/.03)$. Assume the local line equations apply during expansion,

$$
 \tau\dot F_B+F_B=2\sqrt\gamma\,l-\gamma v,\qquad
 h\dot F_E+F_E=-\Gamma v,\qquad
 \dot\phi=v,\qquad \dot v=F_B+F_E-3Hv-V' .
$$

Use $F_E=-\Gamma v$ directly for $h=0$. The combined incident power $I$, outgoing power $O$ and heating rate $Q$ per proper area are

$$
 I=l^2,\qquad O=(F_B/\sqrt\gamma-l)^2,\qquad Q=F_E^2/\Gamma .
$$

Assume hot output immediately thermalizes. Count the spring energies as potentials with opposite pressure. Then

$$
 \dot r+4Hr=Q,\quad
 \rho=r+\tfrac12v^2+V+\frac{\tau F_B^2}{2\gamma}+\frac{hF_E^2}{2\Gamma},
 \qquad \dot\rho+H(3v^2+4r)=I-O .
$$

The last equality follows by differentiating the springs and adding the field and radiation budgets. In the control, route the entire $O$ to a thermalizing dump on the wall, replacing $(Q,O)$ by $(Q+O,0)$.

For radial waves the normal stress is $I+O$, even for a coherent pair. Cross terms cancel between the squared time and normal derivatives of a massless scalar. With the [two-face normalization](../HDBLAST_RESERVOIR_20270101/feedback.md), the signed outward power from the wall is $O-I$. Hence

$$
 \mathcal E=H^2+z^2=\rho(2+\rho)+U,\qquad
 \dot H=z^2-2U-S(3v^2+4r)-(I+O),
$$
$$
 \dot U+4HU=2S(O-I)-2H(I+O).
$$

Indeed $\dot m_{\rm src} z^4=-2(S+H)I$, so the excess $U-m_{\rm src} z^4$ starts at zero and obeys

$$
 (\partial_t+4H)(U-m_{\rm src}z^4)=2(S-H)O .
$$

The control recovers the old single-stream mass exactly. For equal lags at shutoff, $U=.0292254$ while $m_{\rm src}z^4=.0085631$. By then $\int O\,dt=.0193851$. A further $.0367674$ leaves before the cut. Total $\int Q\,dt=.00061942$ amounts to 0.972% of $\int I\,dt=.0637172$. These are unweighted integrals of local powers. They answer a different question from the share of the expansion constraint at a given time.

## Why the equal-lag fraction is so small

Set $D=F_B/\gamma-F_E/\Gamma$. After shutoff at $t_o$, equal lags give $D=D_o e^{-(t-t_o)/\tau}$. Thus the late heat follows the outgoing power with ratio $\kappa=\Gamma/\gamma=.005$. To account for expansion define $A(0)=0$, $\dot A+4HA=O$. At the cut $t_c$,

$$
 \frac{U_c-m_{{\rm src},c}z_c^4}{2A_c}
 =\frac{\int_0^{t_c} e^{4N}(S-H)O\,dt}{\int_0^{t_c} e^{4N}O\,dt}
 \simeq .781157 .
$$

The old source term is negligible there. The predicted $2r_c/U_c\simeq .005/.781157$ agrees with the value $.00640076$ in the evolution.

For a check on the transient, set $f=e^{4(N_o-N_c)}$ and $K=fD_o^2/(2/\tau-4S_o)$. Since $\rho$ decreases after shutoff and $H<S$ on these histories, $\int_{t_o}^{t_c} e^{4(N-N_c)}D^2dt\le K$. Expanding $Q=\Gamma(F_B/\gamma-D)^2$ and using Cauchy–Schwarz gives

$$
 |r_c-\kappa A_c|\le f|r_o-\kappa A_o|+\Gamma(K+2\sqrt{KA_c/\gamma}).
$$

With the computed endpoints the right side is below $10^{-70}$. This estimates physical memory of the early mismatch. Floating-point errors are much larger.

## A bound between time samples for either lag

The following comparison uses only coarse numerical conditions at shutoff. For both reciprocal histories the values there satisfy

$$
 z_o^2>.095,\quad \int_0^{t_o}Q\,dt<.00044,\quad
 \mathcal E_o<.34^2,\quad U_o>.029,\quad r_o<.00026,\quad L_o<.00001,
$$

where $L$ is the auxiliary quadratic below. Before shutoff on the expanding branch, $\mathcal E\ge z_o^2$ and $r\le\int_0^{t_o} Q\,dt$, giving $2r/\mathcal E<.01$.

After shutoff, while $0\le H\le.34$, $S-H\ge.66$ and $U$ stays positive. Then $\dot{\mathcal E}=-2H[2U+S(3v^2+4r)+O]\le0$. This keeps $H<.34$ for continued expansion. Set $u=-F_B/\gamma$ so $O=\gamma u^2$. We will use $L\ge0$ satisfying

$$
 (\partial_t+4H)L\le 2u^2-(F_E/\Gamma)^2 .
$$

For $h=\tau$ take $L=2\tau D^2$. Its derivative plus $4HL$ is $-(4-8H\tau)D^2\le-2D^2$, and $(F_E/\Gamma)^2=(u+D)^2\le2u^2+2D^2$.

For $h=0$ let $x=(v,u,\tau V')^T$ and $L=\tau x^T P x$ with

$$
 P=\tfrac12\begin{pmatrix}7&-4&4\\-4&3&7\\4&7&200\end{pmatrix},
 \qquad \tau\dot x=B x,\qquad
 B=\begin{pmatrix}
 -\tau(3H+\Gamma)&-\tau\gamma&-1\\
 1&-1&0\\
 \tau^2 V''&0&0
 \end{pmatrix}.
$$

Here $|V''|\le 2(.039)/.03^2<87$. The [rational checks](drive.py) verify positive leading principal minors for $P$ and for

$$
 \operatorname{diag}(-1,2,0)-B^T P-PB-4\tau H P
$$

at all four corners of $[0,.34]\times[-87,87]$ in $(H,V'')$. Affinity gives positivity throughout the rectangle, proving the required inequality since $F_E/\Gamma=-v$.

Consequently, for either lag,

$$
 (\partial_t+4H)(2r+2\Gamma L)\le 4\Gamma u^2=.02O
 \le .018\,(\partial_t+4H)U .
$$

At shutoff $2r_o+2\Gamma L_o<.000521<.018U_o$. Multiplication by $e^{4N}$ and integration therefore give **$2r<.018U$** for as long as regular expansion continues with these equations and no new input. The argument is conditional on the shutoff bounds. It allows later scalar oscillations and does not require resolving every one numerically.

This last comparison also allows an independent heat loss $J$ with normal stress $0\le P_J\le J$ after shutoff, provided $r$ remains nonnegative, the force laws remain unchanged and nothing returns. The extra terms in $\dot r,\dot{\mathcal E},\dot U$ are respectively $-J,-2HP_J,2(SJ-HP_J)$. Each strengthens the corresponding inequality. The numerical examples use $J=0$.

## Repetition and limits

Run `python3 -IB drive.py` with NumPy and SciPy. The primary Radau integration evolves $H,U$ and resolves joins at $w=.02,.78,.8$. Relative constraint errors at accepted steps were below $5\times10^{-11}$. LSODA repeats the calculation with half the step cap, evolves $b$ and $U-m_{\rm src}z^4$ and uses the positive constraint root for $H$. Accelerated gains agreed within $10^{-7}$ e-folds. Both check $\rho$ against integrated continuity, with absolute discrepancies below $10^{-10}$. The program compares the [table](drive.csv) and checks the quadratic inequalities using rational arithmetic. The histories and shutoff bounds are numerical evidence without interval enclosures. The result concerns the prescribed local input and a cold incident state. A full source, bulk propagation, return signals and a thermal state of the lines remain separate questions.
