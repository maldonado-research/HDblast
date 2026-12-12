# Recoil, return and the energy needed for a turn

On each side of the receiving shell, a pressureless donor emits a radial pulse and absorbs whatever comes back. Absorption increases its proper energy. Emission and absorption both push it inward. The two effects enter the energy and acceleration equations with different signs.

**For the chosen launch and barrier, less than 0.042681 units of comoving energy can go into return and radiation combined through the first crest if the shell subsequently turns outward.** When the crest comes after the last direct ray, this is less than 3.276% of the incident energy. These necessary conditions follow from the junction equations and the sign of the two fluxes. They apply even when the waves change the clock rates between the surfaces.

## Normalization and mass

Use unit AdS length, tension-normalized stress, $G_{AB}-6g_{AB}=6T_{AB}$ and energy per unit solid angle on the unit three-sphere. In the spherical gap let $\rho$ be areal radius and let $A,B$ denote directions in the radial time-radius plane. Define

$$
f=(\nabla\rho)^2=1+\rho^2-\mu/\rho^2 .
$$

The two radial null streams have zero trace in this plane. The radial Einstein equations and the derivative of the definition of $f$ give

$$
\nabla_A\nabla_B\rho=(\rho+\mu/\rho^3)g_{AB}-2\rho T_{AB},
\qquad
\nabla_A\mu=4\rho^3T_{AB}\nabla^B\rho .
$$

In particular, for a unit timelike tangent $U$ with normal $n$ and proper time $z$,

$$
\frac{d\mu}{dz}=4\rho^3[-T_{UU}U(\rho)+T_{Un}n(\rho)] .
$$

The masses $\mu_d$ at the donor and $\mu_w$ at the receiver need not agree along an outgoing ray that crosses a return stream.

## The donor

Use a prime for donor proper time $s$. Let $R$ be the donor radius, $v=R'$, $E$ its total proper energy, $P$ its outward power and $Q$ the power it absorbs from the gap. The normal points from the empty interior into the gap, so $T_{UU}=T_{nn}=(P+Q)/R^3$ and $T_{Un}=(Q-P)/R^3$. The interior is pure AdS. The pressureless surface energy equation and angular Israel condition read

$$
E'=Q-P,\qquad
\beta_i=\sqrt{1+R^2+v^2},\qquad
\beta_g=\beta_i-2E/R^2,\qquad
\mu_d=4E(\beta_i-E/R^2).
$$

Here $\beta_i$ and $\beta_g$ are the signed values of $n(\rho)$ on the two faces. On the ordinary untrapped branch, $B_\pm=\beta_g\pm v$ are positive. From the mass derivative,

$$
\mu_d'=-4P B_+ +4Q B_- .
$$

With $K_{ab}$ defined by projecting $\nabla_a n_b$, the temporal Israel condition fixes the jump of the normal acceleration. Applying the Hessian equation on each side gives

$$
\frac{v'+R+\mu_d/R^3+2(P+Q)/R^2}{\beta_g}
-\frac{v'+R}{\beta_i}=\frac{4E}{R^3}.
$$

Solving this equation gives the recoil without dividing by $v$. It holds through the donor's change of direction.

$$
v'=-R-\frac{2E\beta_i}{R^3}-\frac{\beta_i(P+Q)}{E}.
$$

Differentiating $\mu_d$ from the angular condition with these rates recovers the mass derivative. The [coupled calculation](coupled/check.py) uses a regular rapidity variable,

$$
\alpha=\operatorname{asinh}\!\left(\frac{v}{\sqrt{1+R^2}}\right)-\log(E/E_0),
\qquad
\alpha'=-\frac{R\beta_i}{1+R^2}-\frac{2E}{R^3}-\frac{2Q}{E}.
$$

The [two-oscillator law](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/native/check.py) prescribes $P$ on the donor's own clock. With its energy coordinates $y$, damping vector $\mathbf c$ and initial norm one, the signed signal is $q=-\mathbf c\cdot(y_3,y_4)$ and $d\|y\|^2/ds=-q^2$. Through the specified emission interval,

$$
P=E_0q^2/2,\qquad X=E_0-\int_0^s P\,ds=\frac{E_0}{2}(1+\|y\|^2),
\qquad D=\int_0^s Q\,ds,\qquad E=X+D.
$$

After cutoff $P=0$ and $X$ stays fixed. Returned energy enters as passive rest mass. This assumption changes donor motion and timing without directly exciting its oscillators or generating tangential pressure. The calculation leaves open what physical matter could realize that absorption law.

For a return ray emitted by the receiver at proper time $\tau_e$ and absorbed by a donor at $s$, with $L$ the total power density returned from the receiver toward both sides,

$$
Q(s)=\frac{a(\tau_e)^3 L(\tau_e)}{2}
       \left(\frac{d\tau_e}{ds}\right)^2 .
$$

The factors of the clock ratio account for energy per quantum and arrival rate, or equivalently the two covariant indices of the null stress. Before the first return $Q=0$. In the code the physical power $Q$ is called **received**. The array named **Q** holds a signed amplitude at departure.

## The receiver

A dot denotes receiver proper time $\tau$. Set $H=\dot a/a$, $Z=1+e$, $W_\pm=a(Z\pm H)$, and let $g=ds/d\tau$ label successive donor emissions received at the shell. The symmetric input has signed amplitude $j=q g\sqrt{E_0/a^3}$ and total power density $F=j^2=2Pg^2/a^3$. The [clock comparison](clocks.md) uses the gravitational effect of the returning stream. The signed amplitude is an additional matter assumption.

Write $u=\dot\phi$, $r$ for radiation on the shell, $e=V+u^2/2+r$ and $p=-V+u^2/2+r/3$. For the coupling $b(\phi)$, let $\epsilon$ denote the fraction of mismatch sent back. The remaining mismatch and unit friction feed radiation.

$$
L=\epsilon(j-bu)^2,\qquad J=(1-\epsilon)(j-bu)^2+u^2,
$$

$$
\dot u=2bj-(b^2+1+3H)u-V'(\phi),\qquad
\dot r=J-4Hr,\qquad \dot e=F-L-3H(e+p).
$$

The normal points from the receiver into one gap, toward decreasing radius. Reflection symmetry gives $n(\rho)=-aZ$, $K^\tau{}_\tau=-Z+3(e+p)$, $T_{UU}=T_{nn}=(F+L)/2$ and $T_{Un}=(F-L)/2$. The definitions of $f$, its Hessian identity and the mass derivative at the receiver give

$$
H^2=e(2+e)+\mu_w/a^4-a^{-2},
$$

$$
\dot H=a^{-2}-2\mu_w/a^4-(1+e)(3u^2+4r)-F-L,
\qquad \dot\mu_w=-2a^3(W_+F-W_-L).
$$

Positive normal pressure from both beams slows expansion. Using $\dot e$ in the differentiated mass constraint gives the same $\dot\mu_w$ even at $H=0$. When $\epsilon=0$ the donor never gains energy and the [earlier direct-capture equations](https://github.com/maldonado-research/HDblast/tree/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/live) are recovered. With $\epsilon=1$, $J=u^2$. After the last incident ray $F=0$ while $L=\epsilon b^2u^2$ can persist. The remaining gap exterior then admits an ingoing Vaidya description. See [the continuation and separation checks](post/).

## A lower bound on the mass with return

Assume a regular untrapped gap between separated timelike surfaces through illumination, and a regular contracting receiver up to its first return to $H=0$. The following argument only needs $P,Q,F,L,J\ge0$, the donor law above with $X\ge E_0/2$, and the given material and gravity balance. Take the same initial geometry and energy as the two calibrated launches.

Set $A_\pm=\beta_i\pm v$ and $b_0=B_+(0)/E_0$. This $b_0$ refers to the donor clock, separate from the field coupling. Differentiation gives two checks in which the two fluxes enter separately,

$$
(B_+/E)'=-R/E-2A_-/R^3-2Q A_+/E^2,\qquad
(B_-/E)'=R/E+2A_+/R^3+2P A_-/E^2 .
$$

Since $A_+\ge B_+>0$, $(\log(B_+/E))'\le-2Q/E\le-2D'/(E_0+D)$. Integrating,

$$
B_+\le b_0\frac{X+D}{(1+D/E_0)^2}\le b_0 X .
$$

The second inequality uses $X\ge E_0/2$. The [optical bound](clocks.md) gives $gW_+\le B_+$. Consequently the outward mass loss at the wall is bounded even though the donor gains energy. Define

$$
m(s)=\mu_0-2b_0(E_0^2-X^2),\quad
I(\tau)=\int_0^\tau a^4(1+e-H)L\,d\tau .
$$

Start the receiver integrals at first light. With $m$ evaluated on the arriving ray,

$$
\dot\mu_w-\dot m=4Pg(b_0X-gW_+)+2\dot I\ge 2\dot I .
$$

After the last direct ray continue $m$ as a constant. The same inequality then holds with equality. Thus

$$
\mu_w\ge m(s)+2I,\qquad m(s)\ge\mu_0-\tfrac32 E_0 B_+(0)>m_* = 9.38861968 .
$$

The launch uses $a_0=4.7$, $\mu_0=a_0^2$, $R_0=0.999a_0$, $E_0=0.9781151496823585$ and the positive initial velocity from the angular condition. The factor of one half in the minimum remaining energy matters. The estimate would need revision if the oscillators could drain a larger share.

## A budget that survives energy escape

Let $C$ mark the first time the field reaches its crest $A=0.01272$ and $T$ a first shell turn at or after $C$. Write $d=a(T)$, $k=A(2+A)$. Prior to $T$, $a\ge d$ and $H\le0$. The density $e$ alone can decrease when a wave leaves. To keep track of the radiation and the bulk mass together, define

$$
Y=e+\left(\frac{a^4}{d^4}-1\right)r,\qquad
M=\mu_w-m+d^4Y(2+Y).
$$

The radiation and material energy equations give $\dot Y=F-L-3Hu^2+(a^4/d^4-1)J\ge F-L$. The negative term from escape in $\dot M$ is covered by the mass gain because

$$
a^4(1+e-H)-d^4(1+Y)=(a^4-d^4)(1+e-r)-a^4H\ge0 .
$$

Thus $\dot M\ge0$. At the turn $M(T)=d^2-m(T)$ by the gravitational constraint. At the crest $Y_C\ge A+(a_C/d)^4 r_C$. Comparing these two values and dropping a nonnegative square yields

$$
2I_C+2(1+A)a_C^4r_C
\le d^2-m_*-kd^4
\le \frac{1}{4k}-m_* .
$$

The left side covers all energy returned through the crest plus radiation still present. With $a_C^4r_C=\int_0^C a^4 J\,d\tau$, it is at least $2d$ times the comoving loss. Maximizing over $d>0$ therefore gives

$$
\mathcal L_C=\int_0^C a^3(L+J)\,d\tau
\le\max_{d>0}\frac{d-m_*/d-kd^3}{2}<0.042681 .
$$

The maximum occurs at $d^2=(1+\sqrt{1+12km_*})/(6k)$. This test includes radiation and return generated between the end of the pulse and the crest.

If $C$ comes **after all direct illumination**, $m(C)=m(T)$. Then $M(C)\le M(T)$ also gives $\mu_w(C)\le 1/(4k)$. The incident energy $W=\int_0^C a^3F\,d\tau$ has a useful lower bound. During contraction $W_+\le\sqrt{W_+W_-}=\sqrt{1+a^2-\mu_w/a^2}\le\sqrt{1+a_0^2-\mu_w/a_0^2}$. Hence

$$
\dot\mu_w\ge-2\sqrt{1+a_0^2-\mu_w/a_0^2}\,\dot W .
$$

Integrating the derivative of $a_0^2\sqrt{1+a_0^2-\mu_w/a_0^2}$, using $\mu_0=a_0^2$, gives

$$
W\ge a_0^2\left(\sqrt{1+a_0^2-\frac{1}{4ka_0^2}}-a_0\right)>1.303,
\qquad
\frac{\mathcal L_C}{W}<0.03276.
$$

This ratio bounds the combined integrated loss through the crest. It differs from an instantaneous energy share and does not guarantee that a lower loss will suffice. The [arithmetic check](budget.py) uses the archived launch energy as an exact decimal and bounds square roots outward with integer arithmetic at scale $10^{30}$. Run it from this directory with `python -I -B budget.py --research ..`. These numerical bounds concern the stated inequalities. The accuracy of the coupled trajectories requires separate checks.
