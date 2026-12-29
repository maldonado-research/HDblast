# How the trace drives a finite pump

[Exact checks](balance.py) · [Common trace and junction](../HDBLAST_SURFACE_FIELD_20261228/action.md) · [Finite oscillator conventions](../HDBLAST_SURFACE_FIELD_20261228/feedback.md)

**When the trace drops below threshold, the round shell sees one conserved conformal energy.** The pump and the quantum field can still trade that energy in either direction. Even a perfect record of the expansion during such an interval cannot determine the split without further information.

## Model on the common wall

Work in AdS units on the round wall with metric $h=-d\tau^2+R^2d\Omega_3^2$. A dot denotes proper time, a prime denotes conformal time $d\eta=d\tau/R$, and $k=\dot R/R$. Keep the common classical trace $\Phi$ and its two real copies per angular degree. Add a homogeneous classical real scalar $X$ and a real quantum scalar $\chi$. Take a constant $b$, a positive threshold $\phi_c$, and
$$
 u=|\Phi|^2/\phi_c^2-1,\qquad F=[u]_+^3,\qquad
 \nabla_\Phi F=\frac{6[u]_+^2}{\phi_c^2}\Phi,\qquad [u]_+=\max(0,u).
$$
The trace affects $\chi$ through $X$. In the numerical table the column **X** denotes the threshold argument $u$, while **x** denotes the rescaled pump $RX$. The local bare Lagrangian density for the added fields, with the volume factor suppressed, is
$$
 \mathcal L=-\frac12\left[(\nabla X)^2+(\nabla\chi)^2+
 \frac{\mathcal R_h}{6}(X^2+\chi^2)+F(X-b)^2+g^2X^2\chi^2\right].
$$
Here $\mathcal R_h$ is the intrinsic scalar curvature. Normalize the standing waves using the angular average on the unit sphere, so the constant harmonic is one. Work in the added sector's oscillator units with $\hbar=1$. The weight $\xi=10^{-4}$ converts the whole sector to gravitational units per solid angle on the common wall. Count this weight once.

Set $x=RX$, $p=x'$, and expand $R\chi$ in real harmonics $q_{ni}$ with $1\le n\le M$, $1\le i\le n^2$. Removing the conformal boundary term leaves the unit curvature shift on the cylinder, so the angular eigenvalue $n^2-1$ becomes $n^2$. Take an invariant state with identical second moments in each multiplet. Define
$$
 \begin{aligned}
 d&=x-Rb,\qquad K=(p^2+x^2)/2,\qquad A=R^2Fd^2/2,\\
 V&=g^2x^2,\qquad \omega_n=\sqrt{n^2+V},\\
 E&=\tfrac12\sum_n n^2(P_n+\omega_n^2Q_n-\omega_n),\qquad
 \Delta=\sum_n n^2\left(Q_n-\frac1{2\omega_n}\right),\\
 H&=K+A+E .
 \end{aligned}
$$
$Q_n,P_n,C_n$ are the expectations of $q^2,\pi^2,(q\pi+\pi q)/2$ in one real oscillator, with $\pi=q'$. The instantaneous subtraction $-\omega_n/2$ per oscillator belongs to the finite reduced Hamiltonian. It acts on the pump through its derivative. The mode cutoff, this finite prescription and the use of expectation values for backreaction are extra assumptions. The local bare action alone fixes none of them. There is no claim of a covariantly renormalized stress tensor, a quantum pump or a treatment of local stress fluctuations.

## Work in both directions

The oscillator equations are
$$
 Q_n'=2C_n,\qquad P_n'=-2\omega_n^2 C_n,\qquad C_n'=P_n-\omega_n^2 Q_n.
$$
They preserve $Q_nP_n-C_n^2$ and give $E'=\Delta V'/2$. In particular the reference energy differentiates to $V'/(4\omega_n)$ per oscillator. Resetting the state to its instantaneous vacuum would change the dynamics. The coupled equations are
$$
 x'=p,\qquad p'=-x-A_x-g^2x\Delta,\qquad
 A_x=R^2Fd,\quad A_R=RFd(x-2Rb),\quad A_\Phi=\tfrac12R^2d^2\nabla_\Phi F .
$$
The partial derivatives hold the other conformal variables fixed. The resulting three rates are
$$
 E'=g^2xp\Delta,\qquad K'=-pA_x-E',\qquad
 H'=A_R R'+A_\Phi\cdot\Phi'.
$$
Thus $E'<0$ returns energy to the pump. With $J_\pm=\int[\pm E']_+\,d\eta$, the change in $E$ equals $J_+-J_-$. Repeated exchanges can make the accumulated positive transfer exceed the final energy.

Changes in $H$ track two external work terms in conformal units, $dW_{\rm trace}=A_\Phi\cdot d\Phi$ and $dW_R=A_R\,dR$. The corresponding proper energy per solid angle obeys
$$
 d\left(\frac{\xi H}{R}\right)
 =\frac{\xi}{R}\,dW_{\rm trace}
 +\frac{\xi}{R^2}(RA_R-H)\,dR .
$$
The second term equals $-P_a\,d(R^3)$ for the pressure below. Each contribution must be integrated with its radius weight. A positive expansion term means that the expanding surface does net work on the added sector. A negative trace term means net energy passes from this sector into the wave on the wall.

Before the first crossing take $u<0$, $x=p=0$ and $(Q_n,P_n,C_n)=(1/(2n),n/2,0)$. All added stresses and forces vanish until activation, assuming regular unique evolution. If $b=0$, the pump stays at zero even during activation for these initial data. Changing $(b,x,p)$ to $(-b,-x,-p)$ leaves every oscillator frequency and shell observable invariant.

## Why the oscillator energy starts at order twenty

Suppose the first crossing is transverse and the history is smooth on its active side. Put $t=\eta-\eta_*$, $u=st+O(t^2)$ with $s>0$, and $a=R_*^3 b s^3$. Then $F=s^3t^3+O(t^4)$ and $p'$ starts with the forcing $a t^3$. Twice integrating gives
$$
 A=\tfrac12 R_* b a\,t^3+O(t^4),\qquad
 p=\tfrac a4 t^4+O(t^5),\qquad x=\tfrac a{20}t^5+O(t^6),\qquad
 K=\tfrac{a^2}{32}t^8+O(t^9).
$$
Consequently $V=v_{10}t^{10}+O(t^{11})$ with $v_{10}=g^2a^2/400$. The covariance equations give $Q_n''=-V/n+O(t^{12})$ because the changes of $Q_n$ and $P_n$ themselves begin two powers later. Thus
$$
 Q_n=\frac1{2n}-\frac{v_{10}}{132n}t^{12}+O(t^{13}).
$$
The reference variance changes already at order ten. With $h_M=\sum_{n=1}^M 1/n$, expansion of $1/(2\omega_n)$ and the work equation yield
$$
 \Delta=\tfrac14 h_M V+O(t^{12}),\qquad
 E=\tfrac1{16}h_M V^2+O(t^{22})
   =\frac{h_M g^4 a^4}{2560000}t^{20}+O(t^{21}).
$$
The reference subtraction is crucial to the power of $t$. At fixed finite cutoff and $gb\ne0$ the leading term is positive. This local expansion is not uniform in cutoff and assumes an empty incident field. A grazing crossing or an already oscillating pump requires a separate expansion.

## Pressure, force and junction

The proper energy per solid angle is $\xi H/R$. Differentiate with respect to $R^3$ at fixed conformal canonical data, state and trace, taking the negative sign for pressure. On shell a change of field variables in the metric variation contributes terms proportional to the field equations and a boundary term. In these variables $V$ has no explicit $R$ derivative. The added sector gives
$$
 \rho_a=\frac{\xi H}{R^4},\qquad
 P_a=\frac{\xi(H-RA_R)}{3R^4},\qquad
 3P_a-\rho_a=-\xi F(X-b)(X-2b).
$$
The last expression agrees with $X\partial_X U-4U$ times $\xi$ for $U=F(X-b)^2/2$. The quartic term has degree four in both fields together. At $x=p=E=0$ with $F>0$ the instantaneous pressure is $-\rho_a$, and $p'=R^3Fb$.

For each degree $j$, set $\lambda_j=j(j+2)$ and $v_j=\dot\Phi_j$. Let $S$ be the incident characteristic on one face and $B=2v-S$ the return. The two faces give common trace momentum $2ZR^3v$. Varying $\xi H/R$ with respect to $\Phi$ gives
$$
 \dot v_j=\frac{S_j-v_j}{Z}-3kv_j-
 \left(\mu^2+\frac{\lambda_j}{R^2}\right)\Phi_j
 -\frac{\xi d^2}{4ZR^2}\partial_{\Phi_j}F.
$$
Multiplying the last term by $2Zv_j$ and summing cancels the right side of
$$
 \dot\rho_a+3k(\rho_a+P_a)=\frac{\xi}{R^4}A_\Phi\cdot v .
$$
The extra force is radial in copy space. Its torque vanishes, so the charge assigned to one interior remains $q=ZR^3\sum_j\Phi_j\times v_j$ with $\dot q=R^3\sum_j\Phi_j\times(S_j-v_j)$. The cross denotes the two-dimensional determinant.

Let $D=\sum_j\lambda_j|\Phi_j|^2/R^2$. The total material density and pressure, tension included only through $\sigma$ in the junction, obey
$$
 \rho=Z(|v|^2+D+\mu^2|\Phi|^2)+\rho_a,\qquad
 P=Z(|v|^2-D/3-\mu^2|\Phi|^2)+P_a,\qquad \sigma=9/8+\rho .
$$
Use the single-face bulk flux $J=v\cdot(S-v)$ and normal stress $P_\perp=(|v|^2+|v-S|^2-D)/2$. Then
$$
 \begin{aligned}
 \dot\rho+3k(\rho+P)&=2J,\qquad
 k^2=\sigma^2-1-R^{-2}+m_R/R^4,\\
 \dot m_R&=-4R^4(\sigma J+kP_\perp),\\
 \dot k&=R^{-2}-2m_R/R^4-3\sigma(\rho+P)-2P_\perp.
 \end{aligned}
$$
Differentiating the constraint on the expanding branch gives the last equation. The two work transfers internal to the wall have already canceled. Under time reversal $k,v,p,C_n$ reverse sign and $(S,B)$ goes to $(-B,-S)$. Both $J$ and $E'$ reverse. Reversing a complete history would also require the corresponding reversed bulk and source data.

### Holding the radius in the interaction fixed

One diagnostic changes the reduced Hamiltonian to $A_*=\tfrac12 R_f^2 F(x-R_f b)^2$ with $R_f=2.5$ fixed throughout the launch. The actual radius $R$ still evolves. In this control $A_R=0$, $A_x=R_f^2F(x-R_f b)$ and the trace acceleration contributed by the sector is $-\xi R_f^2(x-R_f b)^2\nabla_\Phi F/(4ZR^4)$. Now $P_a=\rho_a/3$ even during activation, and expansion removes proper energy whenever $H>0$ and $k>0$. Any accumulated conformal energy must enter through the trace. This control changes the forces as well as the pressure, so differences in the final energy include the response of the whole trajectory.

## What the expansion and the counts reveal

On an interval with $u\le0$, both $F$ and its gradient vanish. Then $H=K+E$ is constant, $P_a=\rho_a/3$, and $0\le E\le H$ by the ground-state bound. Any two regular solutions with equal $H$ and identical remaining data have the same round geometry and trace until reactivation. This follows by uniqueness of the closed equations for those variables. In general $g^2x^2$ is still changing, so particle counts refer to a specified basis at a specified time.

There is a strict finite-time restriction if $K$ starts positive. With $N_n$ the mean instantaneous count per oscillator, $E=\sum n^2\omega_n N_n$ and $|\omega_n Q_n-1/2-N_n|\le\sqrt{N_n(1+N_n)}$ by Cauchy–Schwarz. Applying that inequality again across levels, using $\omega_n\ge n$, gives $|\Delta|\le E+\sqrt{E(E+h_M)}$. Since $|xp|\le K$,
$$
 K(\eta_0+t)\ge K(\eta_0)
 \exp\left[-g^2\left(H+\sqrt{H(H+h_M)}\right)t\right],\qquad t\ge0
$$
as long as the trace stays below threshold. This simple bound can be very weak. The [transfer calculation](transfer.md) retains more information about the state.

For an exact example set $x=p=1$, $g^2=385/144$, $M=3$. The frequencies are $(23,31,41)/12$. Prepare levels two and three in their instantaneous vacua. For level one use $Q_1=r/(2\omega_1)$, $P_1=\omega_1/(2r)$, $C_1=0$. At $r=2$ and $r=1/2$ the two pure squeezes have the same energy and opposite signs of transfer,
$$
 E=\frac{23}{96},\qquad H=\frac{119}{96},\qquad
 E'\big|_{r=2}=\frac{385}{552},\qquad E'\big|_{r=1/2}=-\frac{385}{1104}.
$$
These are admissible instantaneous data. Their preparation by the chosen empty launch is a separate question.

Every real oscillator evolves by an even quadratic Hamiltonian along the self-consistent classical history. Its parity commutes with the generator for every value of $x$. From vacuum every individual count stays even in the instantaneous number basis. A zero-chemical-potential thermal product at inverse conformal temperature $\beta>0$ gives a geometric count law with ratio $e^{-\beta\omega_n}$. The probability of at least one odd result therefore bounds the total variation distance of the full count laws from below by
$$
 1-\prod_{n=1}^M(1+e^{-\beta\omega_n})^{-n^2}.
$$
For the lowest oscillator alone the bound is $1/(e^{\beta\omega_1}+1)$. This comparison assumes ideal number measurements. The homogeneous classical pump can change occupation and exchange energy, while leaving this restriction on counts intact.

Run **python3 -IB balance.py** for exact checks on 864 rational shell states and their time reversals under both radius laws. They include all fourteen real oscillators through level three, the vacuum subtraction, both work signs, the pressure trace, torque, flux and differentiated junction constraint. A separate series calculation evolves the covariances and pump through order 21 for a prescribed moving radius and transverse crossing. These tests exercise local identities on prescribed data. They do not estimate errors in a numerical history.
