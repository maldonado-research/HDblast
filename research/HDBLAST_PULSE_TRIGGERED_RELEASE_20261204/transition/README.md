# A finite pulse coupled to a metastable scalar on the shell

The parent calculation reached a region of constant potential $V_0=0.111$. It did not contain the metastable degree of freedom studied here. At the radius-120 handover we assign the *same* stored energy to the false minimum of a new canonical field $q$. The old freely moving scalar keeps its residual kinetic energy $K$, the neutral mode keeps its dust energy $D_m$, and the original electromagnetic sheet keeps its measured electric and magnetic fields $X,B$. We start the new field at $q=\dot q=0$ with no newly produced radiation. This matches the old energy, pressure and shell constraint at the starting event. The past history of that new state is tested separately. [Parent starts](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Prehistory test](../early/)

## Field, sheet, and energy exchange

With $x=q/F$ and $0<b<1/2$ define the potential by
$$
U=V_0+A[x^4/4-(1+b)x^3/3+bx^2/2],\qquad A=12V_0/(1-2b),\qquad F=\sqrt{A b}/\omega_0 .
$$
It has a metastable minimum at $x=0$, a saddle in the rolling direction at $x=b$, and a zero-energy minimum at $x=1$. Its barrier height is $\Delta U=V_0 b^3(2-b)/(1-2b)$. We fix the small-oscillation frequency $\omega_0=4$ and the proper-time friction coefficient $\Gamma=4$ for both principal tests. The friction deposits $\Gamma\dot q^2$ into a positive massless fluid $R$. Its thermalization and microscopic decay channels require separate physics. The parameter choices were explored on the finest center preparation before applying the same benchmark to the other three records.

We compare two couplings. In the parity-even case $b=0.0002$ and $k(q)=k_0\exp[\tanh(q/(Fb))]$ multiplies the electromagnetic kinetic term. The parity-odd case treats $q$ as a pseudoscalar, uses $b=0.0003$, $k=k_0$ and a coupling to the electromagnetic dual with coefficient $\lambda=200000$ in the wall equations below. The parity-even case has $\lambda=0$. The measured initial sheet density sets $k_0=2S_0/(X_0^2+B_0^2)=0.04$ to recorded precision. The parity-odd drive requires an oriented field configuration with nonzero $\boldsymbol E\cdot\boldsymbol B$. The signs specify the chosen homogeneous sector. Each two-sided incoming amplitude $I$ is evaluated in shell proper time and the outgoing amplitude is $O=X-I$. We write $P=kX$ for the electric displacement. The equations are

$$
\begin{aligned}
\dot q&=v, & \dot v &= -(3H+\Gamma)v-U_q +k_q(X^2-B^2)/2+2\lambda BX,\\
\dot P&=-2HP-2kB/a-2(X-2I)-2\lambda Bv,& \dot B&=2X/a-2HB,\\
\dot R&=\Gamma v^2-4HR,& S&=k(X^2+B^2)/2 .
\end{aligned}
$$

Scalar work from the $k_q$ and $\lambda$ terms is debited from the sheet. The parity-odd term needs no separate energy density. With $J=I^2-O^2$, $P_n=I^2+O^2-B^2/2$, $u=\mu/a^4$, $K=K_0e^{-6N}$, $D_m=D_{m0}e^{-3N}$, and $N=\ln(a/a_0)$, the live gravitational and matter equations close on the shell:

$$
\begin{aligned}
e&=U+v^2/2+R+S+K+D_m,& p&=-U+v^2/2+(R+S)/3+K,\\
\dot N&=H=\sqrt{e(2+e)+u-a^{-2}},& \dot u&=-4Hu-4[HP_n+(1+e)J],\\
\dot e+3H(e+p)&=2J .
\end{aligned}
$$

We use the expanding branch while $\mu\ge0$. An external pulse can exhaust this mass budget. Continuing such a run as if its mass stayed fixed would change its physics. The energy check reintegrates the pressure work and both incident and outgoing fluences. The separate log-radius solver evolves a different set of gravitational and matter variables and checks these trajectories. [Independent equations and replay](../independent/) · [Analytic gates](../gate/) · [Live-mass derivation](../../HDBLAST_BULK_CAUSAL_REACH_20261204/flux/)

## Prescribed-pulse comparisons

Here $I=I_0\sin^2(\pi t/T)$ for $0<t<T$, and zero outside. $T=0.5$, $I_0=2\times10^{-5}$, giving two-sided incident fluence $2\int I^2dt=1.5\times10^{-10}$. This waveform controls the comparison. A separate calculation generates a wave from a finite oscillator driven by its own motion and by the returning field. [Finite emitter](../emitter/)

| Finest center at radius 120 | First saddle time | First new-radiation majority | E-folds of radiation majority through $t=12$ |
|---|---:|---:|---:|
| Pseudoscalar, positive pulse | 0.471 | 1.827 | 1.123 |
| Field-dependent kinetic term, positive pulse | 0.493 | 1.887 | 1.127 |
| No incident pulse, either coupling | No crossing | No majority | 0 |

Both pulse choices give at least one uninterrupted e-fold of majority in all four inherited starting records. The incident energy can supply the barrier climb. The energy liberated on descending to the lower minimum supplies the much larger radiation density. An exact energy inequality excludes any later classical crossing from the inherited sheet alone in the no-pulse runs while expansion continues. Reversing the pulse with the initial fields held fixed keeps the pseudoscalar behind the barrier through $t=6$; the parity-even case crosses. At the same energy, increasing the parity-even barrier parameter to 0.0003 prevents crossing during its test. Setting $\Gamma=0$ gives no new radiation even when the field crosses. A successful transition relies on the barrier, coupling, source and dissipation choices.

A local amplitude scan holds all other finest-center pseudoscalar parameters fixed. Crossing by the *end of the pulse* first changes classification in the sampled bracket $[1.87634,1.87647]\times10^{-5}$. Encountering zero bulk mass by that deadline changes classification in $[3.51147,3.51172]\times10^{-5}$. The doubled-amplitude run ends at zero mass earlier than its first saddle crossing. These brackets describe the selected waveform, preparation and deadline and do not establish global monotonicity. Positive solutions reached $t=12$ and the study ends there. [Numerical results and controls](results.json) · [Model](model.py)
