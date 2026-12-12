# Can the first electric rise reach one tenth of the reference field?

**No monotone climb from the specified state with zero electric field can reach $0.1E_0$ by shell time $t=0.0016$.** The monotonicity condition is on the projected conformal electric amplitude. The state may have a small magnetic seed and charged modes close to their instantaneous vacuum. The current acts throughout the rise. The field may stall or turn earlier. A later rebound from a different state is outside this conclusion.

The obstruction involves both the magnetic and electric fields. A rapid rise needs enough magnetic amplitude for the scalar to supply the work. A slower rise accelerates charged modes for longer. We bound the magnetic amplitude from the entire preceding rise, including the energy that previously excited modes could give back. The final part of the proposed climb would still need more work than is available.

This is a theorem about a finite range of momenta in the homogeneous local Dirac model. It uses neither an imposed electric history nor a conductivity law. It does require a specified quantum preparation, a steadily directed field, and bounds on the geometry and the scalar drive. A [separate result below](#allowing-arbitrary-incoming-states) constrains a short rise with arbitrary incoming states.

## Model, units and hypotheses

Use the [Cloud 7 local equations](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_SHELL_CURRENT_20261212/patch.md) in the [earlier, weaker field units](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_SHELL_CURRENT_20261212/early/early.md). In natural units let
$$
L=\frac{50\times10^{-6}}{1.973269804\times10^{-16}}\ {\rm GeV}^{-1},\quad
M_4=2.435\times10^{18}\ {\rm GeV},\quad
E_e=\sqrt{6(2\times10^{-27})}\,M_4/L=0.1 E_0 ,
$$
$$
q=0.303,\quad \Omega_e=\sqrt{qE_e},\quad
\lambda=\Omega_e L,\quad \mu=(0.000511\ {\rm GeV})/\Omega_e,\quad
s=\lambda t,\quad \alpha=a/a_0 .
$$
Here $t$ is shell proper time from a reference event divided by $L$, $a_0$ is the reference radius in units of $L$, and a prime denotes $d/ds$. All sector energies below are spatially averaged densities times $\alpha^4/E_e^2$.

Choose a fixed projection of a commuting long wave with positive curl eigenvalue $+3$, with normalized magnetic and electric components $x,v$. Let $s_z\ge0$ be the start of the monotone segment. It can coincide with the reference event or follow a short initial transient. The deadline is measured from the reference event in either case. The components $x,v$ are the corresponding Cloud 5 amplitudes divided by $a_0^2\sqrt{2\times10^{-27}}$. The local electric field is $E/E_e=v/\alpha^2$. The projected dynamics and the potential increment $I$ satisfy
$$
x'=\frac{3v}{a\lambda},\qquad
v'=\frac{Bu-3/a}{\lambda}x-\frac{J}{\alpha},\qquad
I'=v/\alpha,\quad I(s_z)=0 .
$$
The scalar velocity is $u=d\phi/dt$. The current $J$ is the unitary Dirac current along this projection. There is no direct transfer from a perpendicular component. The field and the scalar may respond to the charges. We assume on the actual interval up to the event or deadline
$$
4.69\le a\le4.71,\qquad
|d\log a/dt|\le0.02,\qquad
|au|\le0.75,\qquad |B|\le5.202\times10^9 .
$$

The proof uses the following particular kinetic model.

* Take the fixed comoving cylinder $|\kappa|\le K=230000$, $0\le l\le0.8$, with both spins, where $\kappa,l$ are longitudinal and transverse momenta at the reference in units of $a_0\Omega_e$. Use the continuum measure with a volume average. Retain every label throughout, with $b=\kappa+\xi+I$, allowing an accumulated signed impulse $|\xi|\le1$ before $s_z$. The finite cylinder is part of the theorem. Adding other modes that can return energy requires a new estimate.
* Each block has $h=(l,m,b)$, $m=\pm\mu\alpha$, $\omega=|h|$ and evolution $i\psi'=(h\cdot\boldsymbol\sigma)\psi/\alpha$, with the Pauli matrices $\boldsymbol\sigma$. Use the energy $w=\omega+h\cdot R$ above the instantaneous filled negative level, where $R$ is the one-body Pauli vector. Write $n=h/\omega$. At $s_z$ require $p_z=(1+n\cdot R)/2\le\varepsilon^2$ in every block, with $\varepsilon=10^{-7}$. This includes the instantaneous vacuum $R=-n$, any allowed block with $|R+n|\le2\times10^{-14}$, and pure states with $|R+n|\le2\times10^{-7}$. No resets or extra energy subtractions are made.
* Use a locally homogeneous field and neglect escape, collisions, spatial gradients and magnetic deflection in the Dirac equation. Magnetic energy and the magnetic drive in the wave equation remain. This test does not justify the local approximation near zero electric field. It gives no ultraviolet limit or thermalization result.
* Take $v(s_z)=0$, $|x(s_z)|\le10^{-8}$. A purely magnetic seed of density $10^{-60}$ in the original shell units has $|x(0)|=\sqrt{10^{-60}/10^{-27}}$ if fully projected, between $3.16\times10^{-17}$ and $3.17\times10^{-17}$. We allow either magnetic sign. Consider a nondecreasing, absolutely continuous $v$ through its first proposed crossing. Plateaus are allowed.

Write $\mathcal D$ for the integral of $w$ with weight $q^2/(4\pi^2)$ per spin against $l\,dl\,d\kappa$, and $C=q^2/(2\pi^2)$ for the combined weight when the same estimate holds for both spins. The current is the same integral of $R_z+b/\omega$. Let $M$ integrate $\pm\mu(R_y+m/\omega)$, with the same sign as $m$. The identity $h\cdot R'=0$ gives $\mathcal D'=I'J+\alpha'M$. In particular,
$$
\left(\frac{x^2+v^2}{2}+\mathcal D\right)'
=\frac{Bu}{\lambda}xv+\alpha'M .
$$
All work exchanged with the charged modes cancels internally. We keep the mass term of either sign.

### The sign at contact

With $x(0)>0$, $u(0)=v(0)=0$ and vacuum current $J(0)=0$, the curl term gives $v'(0)=-3x(0)/(a_0\lambda)<0$. Even if tiny, this initial downward motion excludes a nondecreasing positive rise directly from those contact data. A subsequent zero can serve as $s_z$ only if its state and the ensuing rise meet the hypotheses. We do not assert that the physical solutions stay monotone.

For example, suppose a vacuum start with the $10^{-60}$ magnetic seed returns to $v=0$ by $s_z\le500$ with $\int_0^{s_z}|v|\,ds/\alpha\le10^{-7}$. These conditions suffice for the preparation bounds. The signed displacement $|\xi|$ is at most this integral. The magnetic change is at most $4.5\times10^{-9}$ times the integral by Faraday's law. The Pauli vector rotates about $n$, so the norm of $R+n$ grows at most at rate $|n'|$. The mass and gap estimates below give
$$
|R(s_z)+n(s_z)|\le
\int_0^{s_z}\frac{|b'|+|m'|}{\omega}\,ds
\le\frac{10^{-7}+500(1.27\times10^{-10})}{0.904}<2\varepsilon .
$$
The block stays pure, so $p_z=|R+n|^2/4$. This sufficient condition does not require neglecting the earlier current.

## Bounds before the proposed crossing

We will exclude even $v_f=0.9999$. The scale comparisons in [rise.py](rise.py) give
$$
1.431\times10^8<\lambda<1.432\times10^8,\quad
0.99996<\alpha<1.00004,\quad
0.904<|m|<0.906 .
$$
In fact $|\log\alpha|\le0.02(0.0016)$. Thus reaching physical $E_e$ requires $v\ge\alpha^2>0.9999$. Also $|m'|\le d_m=1.27\times10^{-10}$, and the total variation of $m$ up to the deadline is below $3\times10^{-5}$. As long as $0\le v\le1$,
$$
I\le\int ds/\alpha<K-1,\qquad
x=x(s_z)+c_0 I,\qquad c_0=\frac3{a_0\lambda}<c=4.5\times10^{-9}.
$$
Here the integral starts at $s_z$. The margin of one ensures every crossing needed below lies in the fixed cylinder even with the initial shift $\xi$.

Take a segment $i$ to $f$ with $v_-\le v\le v_+$, $0.34\le v_-<v_+\le1$. Write $D=I_f-I_i$. Removing the magnetic energy derivative from the work identity changes the pump in the $I$ variable to $(Bau-3)x/(a_0\lambda)$. Its coefficient in absolute value is below $\beta=5.84$. Therefore
$$
\frac{v_f^2-v_i^2}{2}+\mathcal D_f-\mathcal D_i
\le\beta\left(|x_i|D+cD^2/2\right)+\left|\int_i^f M\,d\alpha\right|. \tag{1}
$$
The two tasks are to bound how much old excitations might return and to bound the cost of fresh crossings.

## A tail estimate without a speed limit on the electric rise

For fixed $l$, put $\rho_\pm=\sqrt{l^2+m_\pm^2}$ with $m_-=0.904$, $m_+=0.906$, and $w_B=\sqrt{B_0^2+\rho_-^2}$ for a nonnegative momentum distance $B_0$. Here $B_0$ is unrelated to the scalar coupling. On a segment entirely on one side of $b=0$ with $|b|\ge B_0$, let $\Delta m=\int |m'|\,ds$. If $v$ is nonnegative, nondecreasing and bounded by $V\le1$, then the transition amplitude between opposite instantaneous levels is at most
$$
0.70\,\rho_+ V/w_B^3+2.3\,\Delta m/w_B . \tag{2}
$$
For $B_0>0$ an alternative bound useful farther from the crossing is
$$
\frac{\rho_+ V}{2 B_0^3}+\frac{\rho_+^2 V}{32 B_0^4}+
\frac{2.3\,\Delta m}{B_0} . \tag{3}
$$

To prove both, use the unit vector $n=h/\omega$ and a frame $T$ mapping the third axis to $n$, transported by
$$
T'=-\tfrac i2[(n\times n')\cdot\boldsymbol\sigma]T .
$$
In this frame, after removing the diagonal dynamical phase, the generator is off-diagonal. Its electric and mass parts have norms
$$
K_e=\frac{\rho b'}{2\omega^2},\qquad K_m\le\frac{|m'|}{2\omega},\qquad
\rho=\sqrt{l^2+m^2}.
$$
This follows by expanding $n\times n'=h\times h'/\omega^2$. The off-diagonal entries acquire phases with derivatives $\pm 2\omega/\alpha$. As in the [earlier oscillatory tail estimate](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_SHELL_CURRENT_20261212/early/README.md), integrate the electric part by parts against these phases. Dividing by the phase derivative gives a coefficient of norm $f=\rho v/(4\omega^3)$. Apart from constant phase factors its matrix before conjugation by $T$ is
$$
Q=\frac{v}{4\omega^3}(h\times e_z)\cdot\boldsymbol\sigma .
$$
Here $e_z$ is the third coordinate vector. Differentiating the conjugation costs at most $2 f K_m$, since the electric term in $T'T^\dagger$ commutes with $Q$. Differentiating the remaining propagator costs at most $f(K_e+K_m)$ by unitarity. The mass part without integration by parts costs $\int K_m\,ds$.

Let $w=\sqrt{b^2+\rho_-^2}$ temporarily. The electric boundary terms and all terms involving $v'$ or $b'$ in $Q'$ are bounded together by
$$
\frac{\rho_+}{4}\left[
(v w^{-3})_i+(v w^{-3})_f+
\int\left(w^{-3}v'+v|(w^{-3})'|\right)ds\right]
\le\frac{\rho_+ V}{2w_B^3}.
$$
For negative $b$ both factors increase. For positive $b$ integrate the second term under the integral by parts and use $\int w^{-3}v'\,ds\le w_B^{-3}(v_f-v_i)$. No ceiling on $v'$ is used. The terms involving $m'$ in $Q'$ cost at most $|m'|/\omega^3$ per unit $s$. Combining these with $K_m$ and $3fK_m$ costs at most
$$
\int \left(\frac{1}{2\omega}+\frac{11}{8\omega^3}\right)|m'|\,ds
\le 2.3\,\Delta m/w_B .
$$
Finally $\int fK_e\,ds\le [\rho_+ V/(4w_B^3)]\,(\rho_+/\rho_-)\pi/4$ by integrating $K_e$ on a half-line. Alternatively, use $\int_{B_0}^\infty \rho_+^2 V\,db/(8b^5)=\rho_+^2 V/(32B_0^4)$. These estimates bound the operator norm of the phase-removed propagator minus the identity, including intervals where $v=0$. This proves (2) and (3) and allows the tail errors to be added when comparing transition moduli. The input and tested output eigenstates can each be multiplied by a phase independently.

## How much can the previously excited modes return?

Denote by $\mathcal F$ the **final** energy of a subset of modes with $b_i<0$ which we will choose below. We show
$$
\mathcal D_f-\mathcal D_i\ge \mathcal F-L_{\rm old},
\qquad L_{\rm old}+\left|\int_i^f M\,d\alpha\right|
\le 0.005+3\times10^{-6}D . \tag{4}
$$

First allow for the preparation error. For any propagator from $s_z$, let $P$ be the probability of the transition from the initial negative level to the tested positive level. For the actual block let $p=(1+n\cdot R)/2$ at the tested time, so $w=2\omega p$. Then
$$
\sqrt P-\varepsilon-\varepsilon^2\le\sqrt p\le\sqrt P+\varepsilon .
$$
Indeed the effective trace-one matrix $(1+R\cdot\boldsymbol\sigma)/2$ is positive since $|R|\le1$. Decompose its square root in the two initial level projectors, propagate, then project onto the tested positive level. The Hilbert–Schmidt norms of these two parts are $\sqrt{P(1-p_z)}$ and $\sqrt{(1-P)p_z}$. Apply both triangle inequalities.

For modes with $b_i<0$, the entire history from $s_z$ to $i$ lies before their crossing. Estimate (2) with $B_0=|b_i|$ bounds the vacuum transition amplitude there. We can discard final energy outside the chosen subset. Put $r=1.003>\rho_+/\rho_-$, so $\omega_i\le r w_B$. Using $(a+b)^2\le1.01a^2+101b^2$ and integrating in $|b_i|$ from $0$ to at most $K+1$, the vacuum part of the loss per transverse weight is at most
$$
L_{\rm vac} = 2r\left[
1.01(0.70)^2 r^2\frac{2}{3m_-^2}
+101(2.3\cdot3\times10^{-5})^2\,14\right].
$$
Here $\int_0^\infty db/(b^2+\rho_-^2)^{5/2}=2/(3\rho_-^4)$ and $\operatorname{asinh}((K+1)/m_-)<14$. To include the preparation error use $(a+\varepsilon)^2\le1.1 a^2+11\varepsilon^2$ and $\omega_i\le|b_i|+1.21$. The resulting upper bound is
$$
L_-=1.1L_{\rm vac}+11\varepsilon^2\left[(K+1)^2+2(1.21)(K+1)\right].
$$

For modes with $b_i\ge0$ we allow an arbitrary state at $i$. Write $O$ for the Pauli rotation over the segment and $P$ for its transition probability. Since $|O^T n_f-n_i|=2\sqrt P$, $|R_i|\le1$ and $\omega_f\ge\omega_i-\Delta m$, the energy change is bounded below by $-2\omega_i\sqrt P-2\Delta m$. Apply (2) on the segment itself. The integral of $\rho_-/(b_i^2+\rho_-^2)$ over the positive half-line is $\pi/2$, the label interval has length at most $2K$, and $\Delta m\le d_m D/v_-$ because $|dm/dI|\le d_m/v_-$. This last bound follows from $|m|\alpha |H|/\lambda\le d_m$, where $H=d\log a/dt$. The loss per transverse weight is at most
$$
L_+=2r(0.70)r\frac{\pi}{2}+2K(2r\cdot2.3+2)\frac{d_m D}{0.34}.
$$
Both losses have the same transverse weight $C(0.8)^2/2$. With that factor removed, the absolute mass work is at most
$$
2K(2m_+)\frac{1.00004^2\cdot0.02}{1.431\times10^8}\frac{D}{0.34},
$$
since each integrand of $M$ is bounded by $2\mu$. Adding these bounds with their weight gives (4).

## Crossing energy with a changing speed

Use the labels $b_i=-k$, $b_f=D-k$ with $R\le k\le D-R$ for a central half-width $0<R\le11$. In this section $R$ denotes a distance in momentum. Set $\mathcal F$ equal to their final energy, or to zero if $D\le2R$.

Freeze the mass at the crossing $b=0$ on the central part $[-R,R]$. The integrated perturbation in the Hamiltonian in $b$ time is at most $d_m R^2/v_-^2$. Allow another $d_m/v_-$ for the two eigenstate mismatches at the joins, using the half-angle of the rotation of $h/\omega$ and $|h|\ge R$ there. Together with $\varepsilon+\varepsilon^2$ from preparation these errors are below $1.2\times10^{-6}$. The actual tails run from $s_z$ to $-R$ and from $R$ to $f$. For the auxiliary problem freeze both $m$ and $v$ at the crossing and use infinite tails. Inequality (3) applies on all four tails. The mass term summed over the two actual tails costs at most $0.00008/R$. The [Landau–Zener comparison](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_SHELL_CURRENT_20261212/endpoints.md) gives the whole-line transition modulus $\exp[-\pi\rho_c^2/(2v_c)]$, where subscript $c$ denotes the crossing. Independent phases of the input and tested output states do not affect the modulus.

### Averaging the central error over crossing labels

Write $z=I-I_i$, $u_0(z)=1/v(z)$ on this segment. The variation of $u_0$ is at most $V_0=1/v_- -1/v_+$. At fixed central mass, write $\omega_b=\sqrt{\rho_c^2+b^2}$. The instantaneous basis in $b$ is the same at both speeds. Removing dynamical phases with origin at $b=0$ leaves coupling of modulus $\rho_c/(2\omega_b^2)$. The phase difference at $b$ is bounded by $2|\int_0^b\omega_t|u_0(k+t)-u_0(k)|\,dt|$. By unitarity and $|e^{ip}-e^{iq}|\le|p-q|$, the central change in transition modulus is thus bounded by
$$
e(k)=\sum_{\pm}\int_0^R\frac{\rho_c}{\omega_b^2}
\int_0^b \omega_t|u_0(k\pm t)-u_0(k)|\,dt\,db .
$$
Take any upper bound $r_j$ on $\rho_c$ for the transverse range in question. The factor $\rho_c\omega_t/\omega_b^2$ increases with $\rho_c$ for $0\le t\le b$, by logarithmic differentiation. Replacing $\rho_c$ by $r_j$ therefore removes the dependence on $k$ in that factor. Integrating a translated difference of a function of bounded variation gives
$$
\int_R^{D-R}|u_0(k\pm t)-u_0(k)|\,dk\le t V_0 .
$$
Indeed each element of the variation measure is counted over a set of length at most $t$. Now with $\omega_b=\sqrt{r_j^2+b^2}$,
$$
\int_R^{D-R} e(k)\,dk
\le \frac{2r_jV_0}{3}\int_0^R\left(\omega_b-\frac{r_j^3}{\omega_b^2}\right)db
\le \frac{1.03\,r_j V_0 R^2}{3}. \tag{5}
$$
The last step uses $(1-z^3)/\sqrt{1-z^2}\le1.03$ for $0\le z<1$, with $z=r_j/\omega_b$. Differentiation places the maximum at $(\sqrt3-1)/2$. This is why a brief spike in the rate of rise does not invalidate the bound.

### A quadratic lower bound for the whole subset

Split $l^2$ into 64 intervals of width $0.01$. In interval $j$ round $\sqrt{m_+^2+j/100}$ up to $r_j$ and set
$$
\begin{aligned}
a_j&=\exp[-\pi r_j^2/(2v_-)]
-\frac{2r_jv_+}{R^3}-\frac{r_j^2 v_+}{8R^4}
-\frac{0.00008}R-1.2\times10^{-6},\\
b_j&=2(1.03)r_j V_0 R^2/3 .
\end{aligned}
$$
Downward rounding of the exponential is allowed. The final energy of an allowed block is $2\omega_f p_f$, where $p_f\ge(a_j-e(k))_+^2$ and $x_+=\max(0,x)$. Use the smaller weight $2(D-k)$ in place of $2\omega_f$. Its integral is $D(D-2R)$ and its maximum is at most $2D$. Thus (5) bounds the weighted mean of $e(k)$ by $b_j/(D-2R)$. Jensen's inequality gives the corresponding lower bound $(a_j-b_j/(D-2R))_+^2$ for the weighted mean probability.

Choose any $h_j\ge0$. The inequality $z_+^2\ge2h_j z-h_j^2$ then gives
$$
\mathcal F\ge G D(D-2R)-J_0 D,\qquad
G=\frac{C_-}{200}\sum_j(2h_j a_j-h_j^2),\quad
J_0=\frac{C_-}{200}\sum_j 2h_j b_j . \tag{6}
$$
Here $C_-=q^2/(2(22/7)^2)<C$ and each interval has $\int l\,dl=1/200$. The weight can be reduced before applying the linear inequality since the probability is nonnegative. We use $h_j$ near $(a_j-b_j/(d-2R))_+$ at a chosen sample $d$. Every choice below gives $G>0$, so (6) also holds trivially for $D\le2R$.

## Bounding the magnetic amplitude and excluding the final rise

Equations (1), (4) and (6) imply on every tested segment
$$
\frac{v_f^2-v_i^2}{2}+G D(D-2R)-J_0D
\le\beta(|x_i|D+cD^2/2)+0.005+3\times10^{-6}D . \tag{7}
$$
Suppose the proposed rise reaches $V=0.85$. Apply (7) from each lower level $v_-$ in the table to its first arrival at $V$. Use $v_+=V$ and the tabulated $d$ to select the weights. Monotonicity gives
$$
|x_i|\le10^{-8}+c v_-\left(K-D/V\right),
$$
since the segment itself uses at least $D/V$ of the available $\int ds/\alpha<K$.

| Starting $v_-$ | $R$ | Strict ceiling $d$ on remaining impulse to $0.85$ |
|---:|---:|---:|
| 0.34 | 11 | 46,000 |
| 0.37 | 10 | 24,000 |
| 0.42 | 9 | 10,000 |
| 0.50 | 7 | 3,500 |
| 0.65 | 6 | 1,000 |

At $D=d$ the left of (7) exceeds the right even dropping the positive electric energy gain. With that gain dropped the difference is a quadratic with positive leading coefficient and negative constant. Hence $D\ge d$ is impossible. To combine the rows let $v_j$ be the listed starting levels, $v_6=V$ and $d_j$ the corresponding ceilings. The total impulse to $V$ satisfies
$$
I_V\le v_1 K+v_1\sum_{j=1}^5(1/v_j-1/v_{j+1})d_j<86523 .
$$
Indeed the time in $ds/\alpha$ before $v_1$ is at least the impulse there divided by $v_1$. Between successive levels divide that segment's impulse by its upper level instead. Adding and collecting the remaining impulses gives the displayed estimate. Consequently $|x_V|<0.00039$.

For the final segment take $v_-=0.85$, $v_+=1$, $v_f=0.9999$, $R=4.75$ and $d=90$. Bring the right side of (7) to the left and use the magnetic ceiling. The required inequality becomes
$$
A_2D^2-A_1D+A_0\le0,\qquad
\begin{aligned}
A_2&=G-\beta c/2,\\
A_1&=2RG+J_0+\beta(0.00039)+3\times10^{-6},\\
A_0&=(0.9999^2-0.85^2)/2-0.005 .
\end{aligned}
$$
The exact check gives $A_2>0$ and $A_0-A_1^2/(4A_2)>0.005$. **No duration of this final segment can close the work deficit** under these hypotheses. The deadline entered through the earlier magnetic and geometry estimates.

## Allowing arbitrary incoming states

There is a shorter, separate test if no vacuum prehistory is available. Start with $v_i=0.85$, $|x_i|\le0.00015$ and $\mathcal D_i\le9$. Normalize the radius at this start, with the same fixed cylinder, equations and geometric bounds. For any monotone rise to $0.9999$, the necessary conditions are
$$
D<1600,\qquad \Delta s<1883,\qquad
\frac{\Delta v}{\Delta s}>7.96\times10^{-5},\qquad \mathcal D_i>0.042 .
$$
The bound on the mean slope is in early units. The starting charge energy here is the spatially averaged energy of the Dirac modes in those units. For a different energy convention it would need rechecking.

Use the [two-endpoint inequality for arbitrary states](https://github.com/maldonado-research/HDblast/blob/bf5af063e8d659b465c170840186c4758e77dc81/research/HDBLAST_SHELL_CURRENT_20261212/endpoints.md). For a block, $|R_i|\le1$ by the fermionic occupation bounds, including for correlated states after spatial averaging. Minimizing the sum of the two energies over that ball gives
$$
w_i+w_f\ge\frac{2\omega_i\omega_f}{\omega_i+\omega_f}P\ge\frac{2k(D-k)}D P ,
$$
where $P$ is the transition probability of the propagator starting at $i$. Estimates (2), (3) and (5) hold with the incoming tail now starting at $i$. Here no preparation error is needed to bound $P$ itself. For $D>2R$, the new weight integrates to $D^2/3-2R^2+4R^3/(3D)\ge D(D-2R)/3$, with maximum $D/2$. The same weighted error allowance suffices. Thus
$$
\frac{G D(D-2R)-J_0 D}{3}
\le\mathcal D_i+\mathcal D_f
\le 2\mathcal D_i-\frac{v_f^2-v_i^2}{2}
+\beta(|x_i|D+cD^2/2)+3\times10^{-6}D .
$$
The right side uses (1) with just the mass work allowance. This argument does not use the vacuum return estimate (4).

Stop at the first of $D=1600$, $\Delta s=1883$ or $v_f=0.9999$. The time stop cannot occur first because $\Delta s\le1.00004D/0.85$. With $R=8$, $d=1600$, $v_-=0.85$ and $v_+=1$, the inequality excludes $D=1600$ even ignoring the electric gain. This proves the duration and slope bounds. For a successful climb use instead $R=5$, $d=100$ and minimize the resulting quadratic lower bound on $2\mathcal D_i$ over $D$. Its minimum exceeds $2(0.042)$.

## Recheck

Run `python -I -B rise.py`. The [checker](rise.py) uses fractions, $3.14<\pi<22/7$, upper square roots at spacing $10^{-6}$, and the lower degree-21 Taylor polynomial for $e^{-z}$ at $z\ge0$. It rounds the resulting amplitude term and the nonnegative coefficients $h_j$ down at spacing $10^{-9}$. No trajectory or numerical quantum propagator is used. These checks establish the numerical inequalities conditional on the equations and hypotheses.
