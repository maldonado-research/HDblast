# How many fixed energies can be ruled out?

For both calibrated source preparations, the direct equal-energy pair channel with **at most 23 distinct, fixed emitted energies cannot reverse contraction** under the assumptions below. If the field must also reach the prescribed crest before or at the first turnaround, **every spectrum with 37 or fewer fixed energies fails that combined requirement**. The bounds apply even to a source that distributes its power differently on every ray and converts any fraction permitted by kinematics. They use the dynamical equations and the source history. They require neither the previously computed receiver trajectory nor a fixed momentum cutoff.

These are sufficient exclusions. The first number of lines that this test leaves open need not succeed. The calculation optimizes a lower bound, so it can leave open spectra that fail the full equations. The numerical part uses conservative allowances on the emitter history. It is conditional on those enclosures, without a formal floating-point interval proof. [Code](check.py) · [Numerical record](results.json)

## Assumptions and notation

* Keep the spherical, reflection-symmetric dust launch with empty shell at rest at $a_0=4.7$, the archived center or offset luminosity, and the [receiver laws](../live/README.md). Require regular separated sources and receiver, positive clock factors and a valid exterior until the putative first turnaround.
* Two equally energetic opposing massless quanta meet locally. They either produce two equal-mass particles without recoil or leave their energy as prompt radiation. Any mixture of these outcomes is allowed. Each line has an arbitrary constant energy $zM_0$ in the emitter frame, where $M_0$ is the initial daughter mass. Lines have no restriction on their spacing or absolute scale. Collisions between unequal lines, additional products, escape and collective extraction of momentum are outside this argument.
* A daughter redshifts with conserved comoving momentum until it decays entirely to radiation. A changing mass exchanges energy with the homogeneous field. The ensemble has isotropic stress. Sum $B$ and $p_B$ over all momentum groups, as in the [cohort calculation](../detune/README.md). Only the receiver equations carry over from the design study, with no restriction to a fourfold energy band or to one momentum. The radiation fluid redshifts as $a^{-4}$ and has no loss channel. There is no preloaded matter or additional power. The canonical field has the nonnegative potential and damping of the [preceding study](https://github.com/maldonado-research/HDblast/blob/29faaf7cade90ff7bd5d6cd343fa7d428b43586c/research/HDBLAST_PULSE_STORAGE_20261212/field/README.md).
* Use emitter proper time $s$, receiver proper time $t$ from first light, and $g=ds/dt$. Here $E$ is the remaining proper energy of one dust emitter, $P=-E'$, $x=E/E_0$, $F=2Pg^2/a^3$. The delivered energy per unit solid angle is $dW=a^3 Fdt=2Pg\,ds$. The quantities $e,p$ exclude the shell tension. Primes denote emitter-time derivatives except for the potential slope $V'(\phi)$. Dots denote receiver-time derivatives.

## 1. Energy that cannot be given to the field

Take a ray on which the daughters have birth speed $v_b=p_b/E_b$ in the local frame. The conserved comoving momentum of one daughter is $a_b p_b$, where the subscript here denotes birth. During contraction its subsequent energy is at least its physical momentum, which is at least $p_b$, whatever happens to the mass. If it decays, the daughter energy converted to radiation enjoys the same lower bound in a comoving volume. Divide the injected energy into pair and prompt portions. Define the following cost on the early interval $0\le s\le s_* = 0.0014$.

$$
C=\int v_b\,dW_{\rm pair}+\int dW_{\rm prompt}.
$$

At any subsequent time through the first turn, particle energy $B$ and radiation $r$ obey $a^3(B+r)\ge C$. Moreover, a particle of current speed $v$ and energy $\mathcal E$ contributes $(3+v^2)\mathcal E\ge 4v\mathcal E$ to three times its energy plus three times its isotropic pressure. The radiation weight is four. Hence

$$
3a^3(e+p)\ge a^3(3B+3p_B+4r)\ge 4C.
$$

This keeps the momentum cost of a moving population even when its mass falls. Treating every above-threshold pair as dust would miss it.

## 2. Budgets for a possible turnaround

Write $R$ for source radius, $V_s=R'$, $\beta_i^2=1+R^2+V_s^2$, $B_s=\beta_i+V_s-2E/R^2$. The [dust mass inequality](https://github.com/maldonado-research/HDblast/blob/29faaf7cade90ff7bd5d6cd343fa7d428b43586c/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/rest/README.md) follows from $(B_s/E)'=-R/E-2(\beta_i-V_s)/R^3<0$ and $d\mu=4B_s\,dE$. Since $x\ge 1/2$ for the emitter, the bulk mass satisfies

$$
22.09\ge\mu\ge 22.09-2E_0 B_{s0}(1-x^2)\ge 9.3886196\ldots>m_*=9.388.
$$

Suppose the contracting shell first returns to $H=0$. The acceleration and constraint are

$$
\dot H=D-3(1+e)(e+p)-F,\qquad D=a^{-2}-2\mu/a^4,
\qquad H^2=e(2+e)+\mu/a^4-a^{-2}.
$$

Thus $\dot H\ge0$ there requires $a^2\ge2m_*$. Throughout the preceding contraction $e$ cannot decrease, because $\dot e=F-3H(e+p)$ and $0\le e+p\le2e$. The constraint at the turn then gives

$$
e\le\sqrt{1+1/(4m_*)}-1<0.01323.
$$

If the crest is reached after the early interval and by that turn, its potential alone is $A=0.01272$. The **crest budget** requires

$$
C\le a_0^3(0.01323-A)=0.05294973.
$$

Even without a crest, the turn itself would require $4C\le a_0-2m_*/a_0$, or $C\le0.176277$ to displayed precision. There is a stronger constraint from the work needed to arrest contraction.

At first light $-0.000046<H<-0.000045$. Throughout contraction before the proposed turn, $D\le(a_0^2-2m_*)/a_0^4<0.007$. The upper bound on $D$ increases up to $a_0$ because $a_0^2<4m_*$. Section 3 bounds the early duration by 0.0014 and the delivered energy from below by 1.1909 in the weaker of the two runs. Therefore at its end

$$
-H_*\ge 0.000045+W_*/a_0^3-0.007(0.0014)>0.01148.
$$

If $C\ge C_0=0.092$, the subsequent $\dot H$ is at most $f(a)=a^{-2}-2m_*a^{-4}-4C_0a^{-3}$. A turn would require $a\ge a_c=2C_0+\sqrt{4C_0^2+2m_*}$. Integrate $dH^2/d\ln a=2\dot H$ from the proposed turn to the earlier radius. Since $f\ge0$ above $a_c$, enlarging the interval gives

$$
H_*^2\le 2\int_{a_c}^{a_0} f(a)\,d\ln a
= [ -a^{-2}+m_* a^{-4}+(8C_0/3)a^{-3}]_{a_c}^{a_0}
=0.0001310385\ldots < (0.01148)^2 .
$$

This contradiction makes **$C<0.092$ necessary for the first turn**, even if the crest has never been reached.

## 3. Receiver-independent bounds during the early pulse

The two oscillator preparations have $0.978<E_0<0.979$ and $x>0.569$ through $s_*$. The last inequality uses monotonicity and the endpoint. Define $Y=g/x$. At first light, $1.842<Y<1.84202$. Write $B_w=a(1+e+H)$ and $g=B_s/B_w$. Differentiating the two clocks cancels the explicit incident flux and yields

$$
xY'=-\frac{[R+2E(\beta_i-V_s)/R^3]/a+D}{1+e+H}-H+3(e+p).
$$

Here $d\log B_w/dt=H-3(e+p)+D/(1+e+H)$. The expression for the other clock follows from the dust identity in section 2.

To check the range used in integrating this equation, continue while $1.80\le Y\le1.89$ and $4.67\le R\le4.72$. Then $g>1$, so elapsed receiver time is less than 0.0014. Neither a turn nor the crest can yet occur. The upper bound $\dot H<0.007$ gives the first statement, and $|\dot\phi|\le\sqrt{2(0.01323)}$ the second. The constraint gives $|H|<0.2$ and thus $a>4.69$ from $a_1>4.69999$ at first light. Also $\beta_i=\mu/(4E)+E/R^2<10.2$, bounding the source excursion from $R_0=4.6953$ by less than 0.0143.

In these ranges $-0.047<D<0.007$. Integrating the acceleration and using $\int Fdt\le e$ gives $H>-0.000046-(0.047+6(1.01323)(0.01323))0.0014-0.01323>-0.015$. Since $\beta_i-V_s=(1+R^2)/(B_s+2E/R^2)<5.1$, the clock formula gives $-1.12<xY'<-0.82$. These estimates keep $R,Y$ strictly inside their assumed ranges through $s_*$. The argument assumes a solution regular to the proposed turn.

The early force is nonnegative apart from the restoring force and damping. For clarity, $|\phi|<0.00023$ by the speed limit, so $|V'|\le64000|\phi|$. Put $u=\dot\phi$, $J(t)=\int_0^t\kappa(B-3p_B)dt$ and $U(t)=\sup_{z\le t}|u(z)|$. With $0<1+3H\le1$ and $|\phi(z)|\le zU(t)$, the integrated equation gives $|u(z)-J(z)|\le\delta U(t)$ with $\delta=t+32000t^2<0.065$. Since $J$ is nondecreasing, $U(t)\le J(t)/(1-\delta)$, so $u(t)\ge0$. Consequently $\dot u\le\kappa e$ up to $s_*$.

On each donor cell $[s_i,s_{i+1}]$ of width $h$, integrate $Y'$ using $x_{i+1}\le x\le x_i$. This gives lower and upper limits $Y_i^-,Y_i^+$ throughout the cell. The lower sum uses $1.842-1.12\sum_{j\le i}h/x_{j+1}$ and the upper sum $1.84202-0.82\sum_{j<i}h/x_j$. In particular

$$
g_i^-=Y_i^-x_{i+1},\quad g_i^+=Y_i^+x_i,\quad
w_i=0.978Y_i^-(x_i^2-x_{i+1}^2)\le W_i,\quad \Delta t_i\le h/g_i^- .
$$

The weight follows from $dW=-2E_0Yx\,dx$. For the field envelope use $(a^6 e)^{\cdot}=a^6 F+3Ha^6(e-p)\le a^6F$. Thus the density throughout this cell is at most the smaller of $0.01323$ and $1.84202(0.979)(1-x_{i+1}^2)a_0^3/4.69^6$. Integrate $\dot u\le\kappa e$ from zero with that constant bound over each upper duration, accumulating displacement with the average of the two bounding velocities. The endpoint upper displacement gives a lower mass ratio $m_i=\exp(-\kappa\phi_{i+1}^{\rm upper})$ valid on the entire cell.

## 4. Optimizing over every placement of the lines

A fixed energy $zM_0$ cannot create pairs on cell $i$ if $z<l_i=m_i/g_i^+$. Otherwise its local birth speed is at least $\sqrt{\max(0,1-1/(g_i^-z)^2)}$ because $M(\phi)\le M_0$. This speed is also a lower bound on the cost fraction if the energy goes to prompt radiation. Assign unit cost to $z<l_i$. A mixture costs at least the minimum across its lines.

Sort the cells by $l_i$, independently of their emission times. Among the eligible lines, the smallest one minimizes this lower bound. Thus each active line serves a consecutive block and any unserved suffix costs its whole weight. Lowering a line to the largest $l_i$ in its block can only decrease that block's cost. This reduces the continuous choice of energies to a finite partition. Let $L(i,j)$ be the summed lower cost of cells $i$ through $j$ at $z=l_j$. For the first $j$ cells and at most $k$ lines, use

$$
D_k(j)=\min_{0\le i<j}\{D_{k-1}(i)+L(i+1,j)\},\qquad
C_k=\min_{0\le j\le n}\left[D_k(j)+\sum_{i>j}w_i\right].
$$

Start with $D_k(0)=0$ and $D_0(j>0)=+\infty$. Tied thresholds can be merged. A small exhaustive enumeration checks the recurrence.

| Maximum distinct energies | Center cost floor | Offset cost floor | Necessary budget |
| ---: | ---: | ---: | ---: |
| 1 | 0.74610 | 0.71536 | 0.092 for a turn |
| 2 | 0.53402 | 0.50969 | 0.092 for a turn |
| 23 | 0.10665 | 0.09328 | 0.092 for a turn |
| 37 | 0.06399 | 0.05312 | 0.05294973 for the crest followed by a turn |

The table rounds the 2,048-cell lower bounds down. The 1,024-cell results use looser enclosures and are also recorded. Each partition supplies its own lower bound. The line counts are conservative common results for the two preparations. Higher counts can fail too.

Two source evaluations use the modal decomposition and the real matrix exponential. The code requires agreement within $10^{-11}$ and assumes node errors below $10^{-9}$, expands the node ranges accordingly, lowers each cost and rounds down to multiples of $10^{-11}$ before the integer minimization. This is a conditional analytic exclusion with a numerical evaluation of finite inequalities. It applies to the stated homogeneous model. A source whose spectrum sweeps continuously, a cascade, momentum loss into another sector or modified junction dynamics calls for a separate calculation.

The [second implementation](crosscheck.py) integrates the real oscillator ODE, orders the cells by **decreasing** threshold and maximizes energy saved relative to putting everything into radiation. The 2,048-cell costs agree within $2\times10^{-8}$ for all 46 line counts. At 4,096 cells the weaker offset floors are 0.09542 for 23 lines and 0.05537 for 37 lines, both still above the budgets. At 1,024 cells the offset bounds alone are too loose for these two exclusions.
