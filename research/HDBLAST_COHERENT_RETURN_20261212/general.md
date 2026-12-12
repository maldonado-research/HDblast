# How much of a returning wave can the donor send out again?

The [passive study](https://github.com/maldonado-research/HDblast/tree/ec189cca9bd28568249ffdc9a71fa0e9cd738e8b/research/HDBLAST_RETURN_FEEDBACK_20261212) deposits returning energy as rest mass. In this supplement, part of the returning wave also drives the donor's oscillators. A unit of energy can therefore arrive at the receiver more than once. The 3.276% passive bound on return plus radiation needs a new derivation.

For this response law, take the quantities integrated through the field crest. Write $W$ for gross incoming energy at the receiver, $W_L$ for energy sent back to the donors and $W_J$ for energy fed into radiation on the receiver. A necessary condition for a crest **after the last direct ray and before or at the first turn** is

$$
\frac{w_\eta W_L+W_J}{W}<0.03276,\qquad
w_\eta=1-0.83134\,\eta^2 .
$$

The parameter $\eta\in[-1,1]$ is a signed amplitude fraction. The coefficient $w_\eta$ is a conservative weight in an inequality. It is neither a measured efficiency nor the fraction of energy that fails to return.

For example, in the sharp-cutoff test with mixture $-1.134765625$ and $\eta=-1$, the shell turns even though return plus radiation through the crest totals about **4.16%** of gross incident energy. The weighted fraction is about **1.45%**. This numerical example shows why applying the passive limit unchanged could reject a working trajectory. It does not invalidate the original bound under passive absorption.

## 1. The donor clock and signed amplitudes

Use source proper time $s$ and receiver proper time $\tau$. Each side contains one donor with a pressureless surface, empty AdS interior, initial proper energy $E_0$ per unit solid angle and radius $R_0$. The receiver sends back total power density $L$, equally divided between its two sides. In the fully returning runs $L=(j-bu)^2$, where $j$ is the signed incident drive at the receiver, $b$ its local field coupling and $u=\dot\phi$. Along a returning ray emitted at $\tau_e$ and received at $s$, the signed donor input and its power are

$$
A(s)=\sqrt{a(\tau_e)^3/2}\,[j-bu]_{\tau_e}\,\frac{d\tau_e}{ds},
\qquad Q=A^2.
$$

Set $A=0$ before first contact. The energy-momentum tensor only determines squared amplitudes. These equations choose a real sign transported along each ray. Writing the reflected amplitude as $bu-j$ instead swaps the two signs of $\eta$. Interference at the donor is a model input. The two null streams are treated as separate stresses in the gap. No phase, polarization or interference stress there is derived from the Einstein equations.

Scale the four oscillator coordinates to $x=\sqrt{E_0/2}\,y$, with $\|x(0)\|^2=E_0/2$. Let $c=(0,0,g_1,g_2)^T$ use the two original damping coefficients. Let $\Omega$ be the skew part of the original generator, with upper right block $\mathrm{diag}(\omega,4\omega)$ and lower left its negative. The emission gate $h(s)\in[0,1]$ closes at the prescribed cutoff. Define

$$
c_s=h(s)c,\qquad \lambda=h(s)\eta,\qquad
M_s=\Omega-\tfrac12c_sc_s^T .
$$

The law for the state, the signed outward amplitude $B$ and its power $P$ is

$$
x'=M_s x+c_s\lambda A,\qquad B=\lambda A-c_s^Tx,\qquad P=B^2 .
$$

The direct term $\lambda A$ is essential. It allows prompt re-emission as well as the delayed response stored in the oscillator state. On reception the corresponding drive is $j=\sqrt{2/a^3}\,B\,ds/d\tau$. At $h=0$ there is no output, and all further absorption goes to rest energy. The remaining oscillator norm can be preserved by free evolution with $\Omega$. A cutoff that kept radiative damping active without accounting for its output would violate the energy balance. This is an externally specified change in coupling. A physical mechanism for closing the gate remains open.

## 2. Two exact donor checks

The constitutive law gives $M_s+M_s^T=-c_s c_s^T$, so

$$
(\|x\|^2)'=\lambda^2 A^2-B^2,\qquad
\varepsilon=\frac{E_0}{2}+\int_0^s(1-\lambda^2)Q\,dz,\qquad
E=\varepsilon+\|x\|^2,\qquad E'=Q-P.
$$

The integrated outward energy can exceed $E_0/2$ since the coherent input can replenish the oscillator. The rest energy $\varepsilon$ never decreases. The passive limit $\eta=0$ retains the prescribed oscillator history for the chosen gate.

For two runs with the **same gate**, oscillator parameters and starting state, let $\Delta$ denote the difference taken at equal donor time. The two runs can have different incident histories, clocks, trajectories and amplitude fractions. Subtract the state equations and repeat the same energy calculation,

$$
\int_0^s(\Delta B)^2\,dz+\|\Delta x(s)\|^2
=\int_0^s[\Delta(\lambda A)]^2\,dz .
$$

Against a passive reference this yields $\int(\Delta B)^2\le\eta^2\int h^2 Q$. The equality tests the waveform, including its sign. The left integral measures squared amplitude differences. Replacing it by the difference of integrated powers would give an incorrect check. Tapering the coupling changes the passive reference too.

## 3. A mass floor that allows renewed emission

Assume the [donor junction equations](https://github.com/maldonado-research/HDblast/blob/ec189cca9bd28568249ffdc9a71fa0e9cd738e8b/research/HDBLAST_RETURN_FEEDBACK_20261212/donor.md) and regular, separated timelike surfaces in an untrapped gap through illumination. The receiver contracts from rest at $a_0=4.7$ until the proposed first turn. In particular $R\le a_0$ on the emitting segment. On the donor set

$$
v=R',\quad \beta_i=\sqrt{1+R^2+v^2},\quad
A_\pm=\beta_i\pm v,\quad B_\pm=A_\pm-2E/R^2,\quad \ell=B_+/E.
$$

The subscripted quantities here are geometric factors, distinct from the amplitudes $A,B$. Both $B_\pm$ are positive on this branch. With local gap mass $\mu_d=4E(\beta_i-E/R^2)$, define

$$
N=2E A_-=\mu_d-2\ell E^2,\qquad K=N+2\ell\varepsilon^2 .
$$

Since $E\ge\varepsilon$, $\mu_d\ge K$. The dust acceleration $v'=-R-2E\beta_i/R^3-\beta_i(P+Q)/E$ and $E'=Q-P$ give, with $G=R+2E A_-/R^3>0$,

$$
N'=2EG+4Q A_-,\qquad
\ell'=-G/E-2Q A_+/E^2 .
$$

Put $D=\int_0^s Q\,dz$. As $E\le E_0+D$, the inequality $N'/N\ge2Q/E$ gives

$$
\frac{N}{N_0}\ge (1+D/E_0)^2
\ge 1+2D/E_0\ge\frac{2\varepsilon}{E_0}.
$$

Write $z=\varepsilon/E\in[0,1]$. Using $A_+A_-=1+R^2$,

$$
z^2\frac{A_+}{A_-}=\frac{4\varepsilon^2(1+R^2)}{N^2}
\le\frac{E_0^2(1+a_0^2)}{N_0^2}<1-\kappa,\qquad \kappa=0.16866 .
$$

Differentiating $K$ now gives

$$
K'=2E(1-z^2)G+4Q\left[A_--z^2 A_+ +z(1-\lambda^2)B_+\right].
$$

For the coherent part, $A_--z^2 A_+\ge\kappa A_-\ge\kappa B_-$. For the passive part,

$$
A_--z^2 A_++zB_+=B_-+(1-z)(2E/R^2+z A_+)\ge B_- .
$$

Taking these bounds with weights $\lambda^2$ and $1-\lambda^2$ and using $\lambda^2\le\eta^2$ gives $K'\ge4w_\eta Q B_-$. With $\mu_0=a_0^2$ and the prescribed launch,

$$
\mu_d(s)\ge K_0+4w_\eta\int_0^s Q B_-\,dz,\qquad
K_0=\mu_0-\tfrac32 E_0 B_+(0)>m_*=9.38861968.
$$

This argument does not assume a bound of $E_0/2$ on integrated emission.

## 4. Return that is still in flight

Let $e$ and $p$ be the material density and pressure on the receiver, $H=\dot a/a$ and $W_\pm=a(1+e\pm H)$. Along a returning ray write $U$ for the positive inward clock factor called $A$ in the [characteristic equations](https://github.com/maldonado-research/HDblast/tree/ec189cca9bd28568249ffdc9a71fa0e9cd738e8b/research/HDBLAST_RETURN_FEEDBACK_20261212/coupled). Its value starts at $W_-$ and is nondecreasing because the crossing outward flux is nonnegative. At the donor $d\tau_e/ds=U_d/B_-$. Thus for rays already absorbed,

$$
4Q B_-\,ds=2a(\tau_e)^3 L(\tau_e)U_d\,d\tau_e
\ge 2a(\tau_e)^3 L(\tau_e) W_-(\tau_e)\,d\tau_e .
$$

On an outward cut, the mass between the donor and the wall includes the returning rays on that cut that have **not** yet hit the donor. The mass increment at fixed outgoing label is $d\mu=2a(\tau_e)^3 L(\tau_e)U\,d\tau_e$ in order of departure time. This contribution is at least its value with $U$ replaced by $W_-$, and its weight can be reduced to $w_\eta\le1$. The two sets of rays partition all departures through the cut. Hence

$$
I(t)=\int_0^t a^3 W_- L\,d\tau,\qquad
\mu_w(t)\ge m_*+2w_\eta I(t).
$$

Receiver time starts at first light. After direct illumination the exterior mass at the wall satisfies $\dot\mu_w=2\dot I$. The inequality therefore persists without requiring the donor to remain visible indefinitely.

## 5. From the crest to the turn

Assume the field reaches the crest of height $V_*=0.01272$ at time $C$ after illumination and the shell first turns at $T\ge C$. Set $d=a(T)$ and $k=V_*(2+V_*)$. Through the contraction $a\ge d$ and $H\le0$. Let $r\ge0$ denote receiver radiation, $J\ge0$ its local injection rate, $u$ the field speed and $V\ge0$ the stated potential. Then $e=V+u^2/2+r$, $e+p=u^2+4r/3$ and $\dot r=J-4Hr$. On $[C,T]$ there is no incident flux. Define

$$
Y=e+[(a/d)^4-1]r,\qquad \mathcal M=\mu_w+d^4Y(2+Y).
$$

The balance laws give $\dot Y=-L-3Hu^2+[(a/d)^4-1]J\ge-L$. Since $Y\ge0$ and $\dot\mu_w=2a^4(1+e-H)L$,

$$
\dot{\mathcal M}\ge
2L\left[(a^4-d^4)(1+e-r)-a^4H\right]\ge0 .
$$

The sign uses $1+e-r=1+V+u^2/2>0$. This monotonicity is needed only from crest to turn. The receiver constraint gives $\mathcal M(T)=d^2$. At the crest $Y(C)\ge V_*+(a_C/d)^4r_C$. Consequently

$$
2w_\eta I(C)+2(1+V_*)a_C^4 r_C
\le d^2-m_*-kd^4\le\frac1{4k}-m_* .
$$

The wall starts empty, so $a_C^4r_C=\int_0^C a^4J\,d\tau$. With $W_L=\int_0^C a^3L\,d\tau$ and $W_J=\int_0^C a^3J\,d\tau$, this implies

$$
w_\eta W_L+W_J
\le\max_{d>0}\tfrac12(d-m_*/d-kd^3)<0.042681 .
$$

The maximum has $d^2=(1+\sqrt{1+12km_*})/(6k)$. To bound gross received energy $W=\int_0^C a^3 F\,d\tau$, the same comparison gives $\mu_w(C)\le1/(4k)$. During contraction $W_+\le\sqrt{1+a_0^2-\mu_w/a_0^2}$ by the constraint and positivity of $\mu_w$. Integrating $\dot\mu_w=-2a^3(W_+F-W_-L)$ yields

$$
W\ge a_0^2\left(\sqrt{1+a_0^2-\frac{1}{4ka_0^2}}-a_0\right)>1.303 .
$$

Dividing gives the 3.276% weighted bound. The [constant check](weights.py) uses exact rational arithmetic and outward square roots for $E_0=0.9781151496823585$ and $R_0=0.999a_0$. It checks the finite numerical bounds. The assumed equations, regularity of the gap, numerical trajectories and microscopic realization of a coherent response require separate tests.
