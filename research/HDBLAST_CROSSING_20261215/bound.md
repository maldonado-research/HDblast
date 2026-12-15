# How much dilution can the first swing provide?

[Study guide](README.md) · [45 bounds](bound.csv) · [Verification](bound.py) · [Numerical crossings](crossings.csv)

**At prior drag 0.30 the first turn is too early for an excess of 0.10 neutrino units.** Even converting the entire remaining scalar and particle energy to visible radiation at that turn leaves an excess above 0.3267 from exit data alone. Using the computed first crossing raises the floor to 0.4713 from that zero through the first turn. The argument allows arbitrary particle production efficiency at the zero, subject to energy conservation and the conditions below. The target 0.10 is illustrative.

## Energy accounting

Use $\sigma=m_\phi(\tau-\tau_e)$ from the [exit calculation](../HDBLAST_DISCHARGE_20261215/delayed.md), $x=a/a_e$, $y=x'/x=H/m_\phi>0$ and $S=-Z$, so $S'=U$. All densities and pressures here are physical values in units of $3M_{\rm Pl,red}^2m_\phi^2$. The hidden sector remains isolated with $\rho_h=W/x^4$. The scalar, particle gas and visible radiation have total density $L$ and pressure $p$ given by

$$
 L=S^2+U^2+\rho_\psi+\rho_v,\qquad
 p=U^2-S^2+p_\psi+\rho_v/3,\qquad
 y^2=L+\rho_h.
$$

Assume $L'=-3y(L+p)$, $U'=-S-3yU-F$, nonnegative densities, $0\le3p_\psi\le\rho_\psi$ and a restoring force $SF\ge0$. For the kinetic gas with mass proportional to $|S|$ the trace satisfies $2SF=\rho_\psi-3p_\psi$. In fact, only the sign of $SF$ will be needed. Prior to the first zero there is only the scalar and hidden radiation, with $F=0$. At a zero allow energy-conserving redistribution with $L,x,y$ continuous. In particular, the velocity can decrease instantaneously. Assume regular evolution between any such events.

A hypothetical complete conversion at a test time would give

$$
 \Delta_{\rm flash}=B_\nu\frac{W}{x^4 L},\qquad
 B_\nu=\frac47(10.75)\left(\frac{10.75}{106.75}\right)^{1/3}.
$$

This uses the same ideal visible entropy history as the exit study. Incomplete conversion at that time gives less visible energy. Subsequent evolution can change the ratio, so the test only assesses dilution **by the stated time**.

## A virial inequality

Take $P=-SU$ and $K=x^3(L-3yP)$. Energy conservation gives $y'=-3U^2-\frac32(\rho_\psi+p_\psi)-2(\rho_v+\rho_h)$ and hence $-3y^2\le y'\le0$. Since $P'=S^2-U^2-3yP+SF$, direct differentiation cancels the oscillating pressure,

$$
 \boxed{K'=-3y'x^3P-yx^3(3p_\psi+3SF+\rho_v).}
$$

The gas term $3p_\psi+3SF$ equals $\rho_\psi+SF$ under the trace law. This is the sign that allows massive intermediates. At a zero $P=0$ on both sides, so $K$ is continuous.

On the first outward excursion $S,U\ge0$ and $P\le0$. Therefore $x^3 L\le K\le K_* = x_*^3 U_*^2$ where the star denotes the first zero and $U_*$ is the velocity immediately **before** redistribution. Set $a_r=x/x_*$ and $s=\sigma-\sigma_*$. Since $a_r^3y^2\le y_*^2$,

$$
 \frac{x^4L}{x_*^4U_*^2}\le a_r\le(1+\tfrac32 y_*s)^{2/3}.
$$

The same estimate applies to every outward excursion starting at a zero, replacing $U_*^2$ with the total $L$ there.

## A bound on the time to turn

For a nonzero outgoing velocity let $\theta=\operatorname{atan2}(S,U)$. Up to the turn,

$$
 \theta'=1+\tfrac32y\sin 2\theta+\frac{SF}{S^2+U^2}\ge1.
$$

Thus $s\le\pi/2$. From $y'\ge-3y^2$ it follows that $y\ge y_* /(1+3\pi y_*/2)$ over this interval. For $b(y)=\frac{3y/2}{1+3\pi y/2}$ a second integration gives $s\le T(y_*)$ with

$$
 T(y)=\int_0^{\pi/2}\frac{d\theta}{1+b(y)\sin 2\theta}
 =\frac{\arccos b(y)}{\sqrt{1-b(y)^2}}
 \le\frac\pi2-\frac{b(y)}{1+b(y)}.
$$

The integral follows by setting $t=\tan\theta$. The last bound uses the chord of the convex function $1/(1+b t)$ for $0\le t\le1$ evaluated at $t=\sin 2\theta$. Immediate removal of the entire scalar gives a zero-duration excursion. Write $Q(y)=[1+3yT(y)/2]^{2/3}$. This is increasing because $y/(1+b(y)\sin 2\theta)$ increases pointwise. The result through the first turn is

$$
 \boxed{\Delta_{\rm flash}\ge\Delta_* / Q(y_*),\qquad
 \Delta_*=B_\nu W/(x_*^4 U_*^2).}
$$

## An alternative using only the exit state

Let $r=y(0)<2/3$, $\beta=W/r^2<1/2$, $E_0=(1-\beta)r^2$, $Z_0=r\sqrt{(2-\beta)/3}$ and $U_0=r\sqrt{(1-2\beta)/3}$. Before the first zero use $\alpha=\operatorname{atan2}(U,Z)$ and $E=Z^2+U^2$. Then $1-3r/2\le\alpha'=1-3y\sin\alpha\cos\alpha\le1$. Also

$$
 (\ln(x^4 E))'=y(4-6\sin^2\alpha),\qquad
 (1/y)'\ge\min(3\sin^2\alpha,2).
$$

Keep only the positive part of the first integrand and use $d\sigma\ge d\alpha$ in the second. With $I=[\alpha+\frac32\sin(2\alpha)]_{\alpha_0}^{\arcsin\sqrt{2/3}}$ this yields

$$
 \frac{x_*^4 U_*^2}{E_0}\le G=\exp\left(\frac{r I}{1-3r/2}\right),\qquad
 y_*\le C=\left[\frac1r+2(\pi/2-\alpha_0)-I/2\right]^{-1}.
$$

Thus $\Delta_{\rm flash}\ge\Delta_{\rm exit}/[G Q(C)]$, with $\Delta_{\rm exit}=B_\nu W/E_0$. Neither particle multiplicity nor decay rate occurs in these inequalities.

## A minimum time even if there are more crossings

The sign of $P$ alternates. An inequality valid for **either sign** follows from $2P\le L$ and $y<2/3$. In fact $x^3P\le K/(2-3y)$, so the virial identity gives

$$
 K'\le\frac{-3y'}{2-3y}K,\qquad
 x^3L\le\frac{K}{1-3y/2},\qquad
 \left(\frac{K}{1-3y/2}\right)'\le0.
$$

Start at any slice $i$ with $L_i>0$, define $X=x/x_i$ and set

$$
 M_i=\frac{1-3y_iP_i/L_i}{1-3y_i/2},\qquad
 B_i=\tfrac32\sqrt{M_iL_i+\rho_{h,i}},\qquad
 \Delta_i=B_\nu\rho_{h,i}/L_i.
$$

Then $X^3L\le M_i L_i$ and $X^{3/2}\le1+B_i(\sigma-\sigma_i)$. For any later conversion meeting $\Delta_{\rm flash}\le d$, the required $X^4L/L_i\ge\Delta_i/d$ implies

$$
 \boxed{\sigma\ge\sigma_i+
 \frac{\max\{0,(\Delta_i/(M_i d))^{3/2}-1\}}{B_i}.}
$$

This holds through any number of isolated energy-conserving zero crossings while the stated force, pressure and isolation assumptions persist. A later change to the scalar potential, a force that violates the sign condition or energy exchange with the hidden sector would require a new analysis.

## Results and replay

The table shows minima over each group, rounded downward. Times use $d=0.10$, measured from exit. The crossing-based time assumes conversion at or after the first zero.

| Prior drag | Cases | First-turn floor from exit | First-turn floor from crossing | Minimum time from exit data | Minimum time using crossing data |
|---:|---:|---:|---:|---:|---:|
| 0.01 | 1 | 0.01234 | 0.02185 | 0 | 1.63 |
| 0.03 | 1 | 0.03760 | 0.06442 | 0 | 1.62 |
| 0.10 | 3 | 0.12724 | 0.20181 | 4.28 | 6.16 |
| 0.30 | 40 | 0.32671 | 0.47130 | 21.54 | 28.04 |

At drag 0.30 the first-turn gain $x^4 L/E_0$ has upper bounds below 2.126 from exit data and below 1.476 with the first crossing. Across the 40 cases the latter time bounds range from 28.048 to 32.989 in units of $m_\phi^{-1}$. These are necessary conditions. They give no guarantee that any particular reheating model reaches the target.

Run `python3 -I -B bound.py` in this directory to verify [bound.csv](bound.csv), or add `--write` to regenerate it. The code joins the 45 prior endpoints to [crossings.csv](crossings.csv), checks the energy normalization and the analytic envelopes, and evaluates both timing bounds. The `from_star` columns use the numerical first zero. The `duration` column starts at that zero, while both `sigma` columns start at exit. The `chord` column gives the looser phase estimate as a cross-check. Add `--turns` to check the phase, virial and dilution bounds on all 1,080 kinetic turns in [turns.csv](turns.csv) and [species.csv](species.csv). The formulas are analytic within the stated assumptions. The quoted values inherit numerical uncertainties in their inputs.

## A conditional exclusion for repeated crossings

Use the [post-turn budget](later.md) and its local variables $s=m_\phi(t-t_t)$, $X=a/a_t$. In this section $L=S^2+U^2+\rho_\psi$ **excludes visible radiation**. Define $d_y=1-3y/2$, $M=X^3(L-3yP)/d_y$, $A=M(0)$ and $B=(w+V_t)/a_t^4$, where $w$ and $V_t$ are the comoving hidden and visible energies when the scale factor at the first zero is set to one. The first turn is at $s=0$. For a target $D$ put

$$
 C_D=\frac{B_\nu w/D-V_t}{a_t^4},\qquad
 X_{\min}=\max(1,C_D/A),\qquad
 J(X)=\int_1^X\frac{u\,du}{\sqrt{Au+B}} .
$$

The post-turn result requires $\int_0^s M(u)\,du/A\ge J(X_{\min})$ at any successful test.

The one-species example below exceeds the [trial mass scale](scales.md). The [first return](return.md) tests the fresh momentum condition only at the next zero.

### The maximum interval between zeros

Assume the field keeps rolling, with simple successive zero crossings, no stopping or sticking, positive kinetic energy on both sides of each zero and no reversal of velocity there. Continue the angle $\theta$ without wrapping it. On every outward arc $\theta'\ge1$. On inward arcs $\sin 2\theta\le0$, so $\theta'\ge1+c\sin 2\theta>0$ with $c=3y_t/2<1$. The interval to the next zero from the first turn and all subsequent intervals between zeros are bounded by

$$
 T_z=\frac\pi2+\int_0^{\pi/2}\frac{du}{1-c\sin 2u}
 =\frac\pi2+\frac{\pi/2+\arcsin c}{\sqrt{1-c^2}}.
$$

First consider a direct irreversible transfer of at least fraction $f$ of **all remaining $L$** to visible radiation at each subsequent zero. Since $P=0$ at a zero, $M$ drops by at least that fraction. By $s=nT_z$ at least $n$ such events have occurred, provided evolution continues that long. The geometric series bounds $\int_0^s M(u)\,du/A\le T_z/f$, including a possible unfinished interval.

Take prior drag 0.30, one species and rest width divided by mass $10^{-4}$. In the 40 [computed first turns](turns.csv), $0.12492<y_t<0.12570$ and $T_z<3.36343$. For a scale comparison use the [empty-state injection](kinetic.md) fraction $f_0=2Nh^2/\pi^4=0.16/\pi^3\simeq0.00516025$. At $D=0.10$,

$$
 \boxed{T_z/f_0<651.80<682.53<J(X_{\min}).}
$$

The assumed direct sink with $f\ge f_0$ would therefore preclude the target at **every later time** in these cases. Injection into massive particles allows some energy to return to the scalar. The following argument isolates the portion that cannot return in a particular kinetic model.

### What survives reversible mass changes?

Suppose every live particle has physical momentum magnitude $p_j\propto X^{-1}$ and energy $E_j=\sqrt{p_j^2+m_j^2}$, with $m_j$ proportional to $|S|$. Let $R=\sum_j n_j p_j$ for physical number densities $n_j$ in momentum bins, in the same normalization as the energy. Then $0\le R\le\rho_\psi$, with equality on the right at every zero. Between injections, take freely redshifting momenta and decays only into visible radiation. Each decay removes momentum energy $p_j$ and deposits $E_j\ge p_j$. At a zero, assume a nonnegative net change of momentum energy summed over all bins. Consequently $v+X^4R$ cannot decrease, where $v$ is additional visible comoving energy since the turn.

Move that portion into the radiation budget by defining

$$
 \widehat L=L-R,\quad \widehat p_\psi=p_\psi-R/3,\quad
 \widehat B=B+R_t,\quad \widehat v=v+X^4 R-R_t .
$$

The Friedmann equation and the total available energy at a test time are unchanged after accounting for $R_t$. The residual gas pressure can be negative. The proof in [the post-turn study](later.md) still works because $2P\le\widehat L$, $y'\le0$, $d\widehat v\ge0$ and the kinetic trace law gives

$$
 3\widehat p_\psi+3SF=\rho_\psi+SF-R\ge0.
$$

At a zero $\widehat L=U^2$, so a fresh injection removing a fraction $f$ of the incoming scalar kinetic energy consumes that fraction of $\widehat M=X^3(\widehat L-3yP)/d_y$. The earlier geometric bound applies to $\widehat M/\widehat A$. At the turn $\widehat A=A-R_t/d_{y_t}>0$ and $\widehat C_D=C_D-R_t$. When $X_{\min}>1$,

$$
 \widehat C_D-\widehat A X_{\min}=R_t(X_{\min}/d_{y_t}-1)\ge0,
 \qquad \widehat A X+\widehat B\le AX+B\quad(X\ge1).
$$

The required expansion and the lower time bound can only increase. Thus even with reversible rest-mass work, the numerical exclusion above holds **if every later crossing adds at least the specified fresh kinetic fraction** under these assumptions.

The calculation of a single crossing cannot establish that premise. Pauli blocking, pre-existing occupations, coherent transitions, rescattering or particle removal back into the field may alter the fresh fraction or the monotonicity of the momentum contribution. The exclusion applies to a conditional continuation of the first turn. It leaves the general repeated Dirac production problem open.

The `--turns` option also checks the 40 spacing and time comparisons against [later.csv](later.csv), and samples $R_t=0,\rho_{\psi,t}/2,\rho_{\psi,t}$ as a numerical check on the analytic comparison.
