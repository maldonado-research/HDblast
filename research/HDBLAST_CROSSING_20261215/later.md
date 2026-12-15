# Early heating puts a lower bound on how long energy must remain available

[Study guide](README.md) · [Virial inequality](bound.md) · [Calculation](later.py) · [1,080 limits](later.csv)

**The more energy that has already become freely redshifting light, the less remains to dilute the old hidden radiation.** An example makes this quantitative. With one fermion species and a decay width equal to $10^{-4}$ of its instantaneous mass, about 77.6% of nonhidden energy is visible radiation at the first turn. In the 40 strongest-drag histories, even the most favorable of the bounds below requires at least another $682.5/m_\phi$ of proper time before a trial excess of 0.10 can be reached. The remaining energy also has to persist. Merely waiting with very little left does not help.

The one-species example exceeds the [trial mass scale](scales.md). It illustrates the timing argument. These conditions concern the model after the first turn. They do not assume that identical particle production repeats. The time estimates depend on the distribution of energy at the turn.

## Separate radiation that cannot be recovered

Set local time $s=m_\phi(t-t_t)$ and local scale $X=a/a_t$ at the first turn. Let $w$ be hidden energy at the preceding zero, and $V_t$ visible comoving energy at the turn, both using $a=1$ at that zero. Use the [kinetic units](kinetic.md). Write

$$
 B=(w+V_t)/a_t^4,\qquad L=S^2+U^2+\rho_\psi,\qquad
 P=-SU,\qquad y^2=L+(B+v)/X^4 .
$$

Here **only** $L$ can still feed visible radiation. All previously emitted radiation remains conformal, and $v$ tracks the extra visible comoving energy since the turn with $v(0)=0$. Require $dv\ge0$ and a decoupled hidden sector. All energies are nonnegative. We retain the [restoring-force assumptions](bound.md), $S'=U$, $U'=-S-3yU-F$, $SF\ge0$ and nonnegative gas pressure. There is no extra source of energy. At isolated zeros the field velocity and gas may change suddenly with total energy conserved.

At the turn $P_t=0$. Assume $L_t>0$ as in the table. If the field and gas have both vanished, the radiation ratio is already fixed. For $y_t<2/3$ define

$$
 A=\frac{L_t}{1-3y_t/2},\quad
 K=X^3(L-3yP),\qquad M=\frac{K}{1-3y/2}.
$$

This use of $K$ is local to the proof. By $2P\le L$ one has $X^3 L\le M$ and $X^3P\le K/(2-3y)$. Subtracting the emitted radiation in the virial identity gives

$$
 K'=-3y'X^3P-yX^3(3p_\psi+3SF)-v'/X .
$$

Since $y'\le0$, it follows that $M(0)=A$ and

$$
 -dM\ge\frac{dv}{X(1-3y/2)}\ge\frac{dv}{X}.
$$

This holds at a zero too, since $P=0$ and $X,y$ are continuous. The drop in $M$ includes pressure and force effects as well as emission. It is a positive mathematical envelope and cannot be identified with a particle number or energy fraction.

## A lower bound on the scale factor and the time

At any finite test time $s$, even if all remaining energy could become visible immediately,

$$
 X^4 L+v \le X M(s)+\int_{(0,s]} X(u)(-dM(u))\le X A.
$$

To reach a trial excess $D$, the left side must be at least $C=(B_\nu w/D-V_t)/a_t^4$. Hence $X\ge X_{\min}=\max(1,C/A)$. Meanwhile $X'=Xy\le\sqrt{AX+B}/X$. Integration gives

$$
 s\ge J(X_{\min}),\qquad
 J(X)=\int_1^X\frac{u\,du}{\sqrt{Au+B}}
 =\frac{2d}{A}\left(1+\frac{\sqrt{A+B}\,d+d^2/3}{A}\right),\qquad
 d=\sqrt{AX+B}-\sqrt{A+B}.
$$

The integration retains the separate redshift of the old radiation. [Independent calculations](independent.py) solve for $\ln X$ by a root search and perform the time integral in that coordinate.

## A stronger condition on the entire history

Let $g=J^{-1}$. It is increasing and concave because $J'>0$ and $J''=(Au/2+B)/(Au+B)^{3/2}>0$ at $X=u$. At a finite test time $s>0$ form the probability measure

$$
 d\mu_s(u)=\frac{-dM(u)+M(s)\delta_s(du)}{A},\qquad 0<u\le s.
$$

It places the remaining weight at the time of the test. Integration by parts gives $\mathbb E_{\mu_s}u=\int_0^s M(u)\,du/A$. The radiation budget and Jensen's inequality now imply

$$
 C\le X^4L+v\le A\,\mathbb E_{\mu_s}X(u)
 \le A\,g\!\left(\int_0^s\frac{M(u)}{A}\,du\right).
$$

Consequently every successful history must satisfy

$$
 \boxed{\int_0^s \frac{M(u)}{A}\,du\ \ge J(X_{\min}).}
$$

This is stronger than a bound on elapsed time alone. It is a necessary condition with no assumption about the phase at which success occurs.

For example, suppose $M(nT)\le A(1-f)^n$ at the end of each completed interval of length $T$ with $0<f\le1$. Monotonicity bounds the integral by $T/f$, including a possible unfinished interval. Thus $f\le T/J(X_{\min})$ when $X_{\min}>1$. One sufficient cause of this decay of the envelope is a transfer at a field zero of at least fraction $f$ of the **then remaining** $L$ directly to radiation in every interval. At such a zero $M$ drops by the same fraction. Turning scalar energy into massive particles that can return energy to the field is different. The single simulated swing supplies no lower bound on $f$ for later swings.

## Examples with one species at prior drag 0.30

All ranges below use the same 40 initial histories and $D=0.10$. The last column uses $T=2\pi$ in mass units, a reference period of the undamped quadratic oscillator. No claim is made that the interacting field has this period.

| Rest width divided by mass | Visible share at first turn | Required additional expansion factor | Lower bound on the integral, in mass time units | Necessary ceiling on $f$ |
|---:|---:|---:|---:|---:|
| 0 | 0% | 4.47–4.92 | 34.0–40.4 | 15.54–18.51% |
| 0.00003 | 44.53–44.67% | 7.52–8.31 | 101.9–121.7 | 5.16–6.17% |
| 0.0001 | 77.60–77.61% | 17.67–19.67 | 682.5–823.7 | 0.763–0.921% |
| 0.0003 | 48.46–48.47% | 7.78–8.62 | 136.6–164.0 | 3.83–4.60% |
| 0.01 | 8.71–8.72% | 4.41–4.86 | 42.9–51.2 | 12.27–14.64% |

**A conditional exclusion.** In the 0.0001 row a decline of the envelope by at least 1% every reference period implies $\int M/A\le200\pi\simeq628.32$. This falls short of even the smallest requirement in that row, at any time. With 30 species at the same width ratio the corresponding requirements are 193.5–228.6, so this particular argument does not exclude a 1% decline. Neither case determines the actual later decline.

[later.csv](later.csv) records $L_t,B,A,X_{\min},J(X_{\min})$ as **remaining**, **radiation**, **envelope**, **expansion_min** and **duration_min**. **sigma_min** adds the time before the turn, starting from the end of sustained acceleration. **periodic_loss_ceiling** is the numerical ceiling on $f$ capped at one. The formulas hold within their assumptions. The tabulated bounds inherit the initial data, the production prescription, the kinetic approximation and numerical errors. A change of potential, a nonrestoring force, additional matter or entropy release, or a bath that can feed energy back needs a separate analysis.
