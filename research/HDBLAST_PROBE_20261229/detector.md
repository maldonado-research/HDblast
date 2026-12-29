# Can a short local measurement locate the oscillating modes?

[Implementation](detector.py) · [Local responses](detector.csv) · [Alternative spectra](imitation.csv) · [Input moments](moments.csv) · [Conformal clock](clock.md)

In the fourteen-oscillator examples a local detector sees a dependence on start time, even when the switch acts on the original ground state. A fourth start time can rule out explanations that put all the oscillation in levels 4 and 5. Allowing more levels restores the ambiguity, even if one knows the total free field energy. This is a test of simulated states and chosen alternatives. It supplies no observation of a cosmic plasma.

## The measurement

After the external ramp finishes, the field evolves freely. On each fresh preparation, place a weak two-level detector at one comoving point. Use a controlled proper gap $1/R$ and a switch $\sin^2(\pi t/L)$ on $0\le t\le L=0.06$ in conformal time. The start delay $d$ runs from the **end** of the ramp. The first-order excitation amplitude operator, up to strength and a common phase, is

$$
 F_d=\int_0^L \sin^2(\pi t/L)e^{it}\,(R\chi)(d+t)\,dt .
$$

The proper time element contributes the factor $R$. Use unit angular-average normalization, so the sum of squared real harmonics at a point is $n^2$ for a complete level. A fixed volume convention can be absorbed into the coupling $\lambda$. Starting in the lower detector state the excitation probability is $\lambda^2 U_d+O(\lambda^4)$ with $U_d=\langle F_d^\dagger F_d\rangle$. No rotating-wave approximation is used. Different delays require separate trials. The four tests need conformal time $T+0.30$ measured from the start of release at radius 4. The [clock bound](clock.md) is necessary for a shell interpretation. Long protocols, including $T=0.4$ with this full delay set, can outlast that clock.

For each real oscillator use $Q=\langle q^2\rangle$, $P=\langle\pi^2\rangle$, $C=\langle q\pi+\pi q\rangle/2$. Define

$$
 N_n=(nQ+P/n-1)/2,\qquad
 x_n=((nQ-P/n)/2,C),\qquad E=\sum_n n^3N_n .
$$

The vector $x_n$ is the real and imaginary part of $\langle a_n^2\rangle$. Equal moments within a level and zero cross terms follow from the separate multiplet symmetries. Free propagation uses $q(s)=q\cos(ns)+\pi\sin(ns)/n$. Put $A=L/2$, $z=wL/2$ and set

$$
 S(w)=\frac{\sin z}{z(1-z^2/\pi^2)},\qquad
 a=S(1-n),\quad b=S(1+n).
$$

This centered window transform divided by $A$ has limits 1 at $z=0$ and $1/2$ at $z=\pm\pi$. Then

$$
 V_n=nb^2/2,\quad W_n=n(a^2+b^2)/2,\quad
 h_{nj}=nab(\cos\theta_{nj},\sin\theta_{nj}),\quad
 \theta_{nj}=2n(d_j+L/2),
$$

$$
 U_j=A^2\sum_n(V_n+W_nN_n+h_{nj}\cdot x_n).
$$

An independent check evaluates the coefficients $f,h$ of $q,\pi$ in $F_d$ by Simpson integration with 512 subintervals. The level contributes $n^2[Q|f|^2+P|h|^2+2C\,\mathrm{Re}(f^*h)-\mathrm{Im}(f^*h)]$. The final term comes from the canonical commutator and fixes the sign of the vacuum response.

## Controls

The table uses `B10b0_three_150` and `B10b1_three_150`, with $T=0.15$. `ground` applies the identical release switch to the initial joint ground. The two `pulse` rows differ in the pump preparation. Detector columns are $10^3 U$. The three original delays are `U0`, `U1`, `U2` and the fourth setting `extra` falls between the first two.

| Preparation | $E$ | 0 | 0.06 | 0.12 | 0.24 | Dephased | Thermal |
|---|---:|---:|---:|---:|---:|---:|---:|
| Switch alone | 9.3119 | 1.6268 | 2.1762 | 2.8648 | 4.3946 | 4.8508 | 4.9553 |
| Centered | 5.4846 | 1.7326 | 2.1585 | 2.6777 | 3.8001 | 4.0570 | 4.1440 |
| Displaced | 13.3188 | 1.8005 | 2.4579 | 3.2825 | 5.1203 | 5.7133 | 5.7766 |

For a free vacuum with three levels the same detector gives $10^3 U=2.6963$ at every delay. `dephased` puts $x_n=0$ at unchanged $N_n$. `thermal` uses $N_n=1/(\exp(\beta n)-1)$ at the same $E$ and cutoff. Detector switching gives clicks even on the free vacuum.

* Every stationary state gives a constant response to identical translated windows. The smallest possible maximum error against a constant is half the range (`flat`). For stationary free states the response is at least vacuum, since the positive-frequency number matrix within each degenerate level is positive semidefinite. With unrestricted energy any constant above vacuum can be realized. Thus `stationary` is the larger of `flat` and the largest deficit below vacuum.
* A stationary additive signal above the switch-alone control would give a nonnegative constant contrast. `stationary_addition` applies the same error formula to that contrast with floor zero. Independent random classical displacements of a centered control add a nonnegative mean squared amplitude even if time dependent. `classical_addition` bounds their error from below by the largest negative contrast in magnitude. The centered pulse exceeds the control at delay 0 and falls below it at 0.24 by $5.94\times10^{-4}$. Changes in the control dynamics or correlated signals remain possible.

## A fourth setting rules out two hidden levels

Compare alternatives in which levels 1 through 3 are stationary at second order and levels 4 through $H$ can have arbitrary allowed $N_n,x_n$. Keep the same complete multiplets and vanishing cross moments. Each pair obeys

$$
 N_n\ge0,\qquad |x_n|^2\le N_n(N_n+1).
$$

These conditions suffice at second order. At fixed $N_n$ a squeezed vacuum attains the outer circle. Mixing squeezing phases fills the disk. Applying the same phase to all copies within a level before mixing preserves the singlet symmetry. A uniform phase average makes a stationary low level.

**Shared baseline.** For $H=5$ append vacuum modes 4 and 5 to the original three-level state and subtract the same five-level detector vacuum from both models. At every $H$ use the analogous common extension. The target is then $y_j=(U_j-U_{\rm vac})/A^2$, computable at the original cutoff. This assumes no change to the simulated low moments on appending spectator vacuum modes.

For chronological delays $(0,0.06,0.12,0.24)$ fix $u=(-37,76,-53,10)$, chosen by numerical exploration. Since $\sum u_j=-4$, stationary low levels contribute nonpositively to $u\cdot y$. At each hidden level set $g_n=\sum_j u_j h_{nj}$ and $D_n=-W_n\sum_j u_j$. For levels 4 and 5 one finds $D_n>|g_n|$. With $t_n=\sqrt{D_n^2-|g_n|^2}$,

$$
 -D_nN_n+g_n\cdot x_n
 \le -D_n N_n + |g_n| \sqrt{N_n(N_n+1)}
 \le (D_n-t_n)/2 .
$$

The maximum occurs at $N_n=(D_n/t_n-1)/2$, $x_n=g_n/(2t_n)$. The program checks attainment independently using the direct detector integral on those squeezed covariances. Writing $B$ for the sum of the two maxima gives $A^2 B\simeq0.00417874$. Even with unlimited field energy the largest absolute response error is at least

$$
 \frac{A^2}{176}\max(0,u\cdot y-B),
$$

since $\sum |u_j|=176$. This `fifth_floor` is $1.495\times10^{-5}$ centered and $2.285\times10^{-5}$ displaced for the examples above. The result excludes a specific placement of the phase dependence. It leaves open other sources of nonstationarity.

## Can more hidden levels imitate the data at exactly the measured energy?

Use vacuum subtraction as above. At a fixed finite $H$ set $e_n=n^3$, $\alpha=W_H/e_H$, $w_n=W_n-\alpha e_n$ and $d=y-\alpha E\mathbf 1$, where $d$ now denotes a reduced data vector. Solve

$$
 J_H=\min\sum_{n=1}^H e_n N_n,\qquad
 d_j=\sum_{n=1}^H(w_n N_n+h_{nj}\cdot x_n),\qquad
 x_1=x_2=x_3=0
$$

with the moment inequalities above. A fit at energy $E$ exists exactly when $J_H\le E$. Any fit is feasible for the minimum. Conversely, add $(E-J_H)/H^3$ to $N_H$ with $x_H$ unchanged. This preserves the moment inequality and all reduced data since $w_H=0$. Thus $J_H$ is a feasibility threshold for these **reduced** data. It depends on the target energy.

For a test vector $v$, put $\ell=\sum_j v_j$, $g_n=\sum_j v_j h_{nj}$, $D_n=e_n-\ell w_n$. Require $D_n\ge0$ on levels 1 through 3 and $D_n>|g_n|$ above. The preceding single-mode inequality gives

$$
 J_H\ge v\cdot d-\frac12\sum_{n=4}^H
 (D_n-\sqrt{D_n^2-|g_n|^2}).
$$

The right side is `dual`. At equality, recover the high-level moments from the maximizing formulas above. In the cases tested, $1/w_1$ is the tightest upper limit on $\ell$ among low levels. When active, an additional level-one occupation `low_N` supplies any nonnegative constant remainder. The code verifies the reconstructed moments, original-window responses and energy. For `matched=1` it includes the final addition at $H$. For `matched=0` a positive dual excess gives a maximum-error lower bound `floor` of $A^2(\mathrm{dual}-E)/\sum_j|v_j|$. The `residual` column checks reduced equations in $U$ units, including for excluded fits. It does not measure distance from an excluded fit to the actual data.

With just the three original delays and $H=4$, the two differences from delay zero fix the two components of $x_4$. Let $N_*=(\sqrt{1+4|x_4|^2}-1)/2$. The remainder $c_0=y_0-h_{40}\cdot x_4-W_4 N_*$ must be nonnegative and $64N_*+c_0/W_1\le E$ is necessary, since level one gives the most stationary response per unit energy. `fourth_only` checks that one condition fails for each tested row.

| Grid and preparation | $E$ | 3 settings $J_5$ | 4 settings $J_7$ | $J_8$ | $J_9$ | 4 settings minimum energy through 512 |
|---|---:|---:|---:|---:|---:|---:|
| three, switch alone | 9.3119 | 6.9231 | 14.0227 | 9.2995 | 6.8836 | 1.6632 |
| three, centered | 5.4846 | 4.5099 | 8.8981 | 5.7234 | 4.1445 | 0.8972 |
| three, displaced | 13.3188 | 10.1454 | 18.0694 | 12.8818 | 9.9346 | 2.8050 |
| full, switch alone | 10.5759 | 8.1532 | 15.8308 | 10.6746 | 7.9940 | 2.0342 |
| full, centered | 6.2494 | 4.6921 | 9.8760 | 6.4121 | 4.6723 | 1.0412 |
| full, displaced | 13.8833 | 10.8166 | 19.1646 | 13.7737 | 10.6483 | 3.0435 |

For these rows three settings can be imitated starting at $H=5$. For four settings the first successful cutoff is **9 centered and 8 displaced** on both grids. A smaller feasible cutoff would also be feasible at every larger one by appending vacua. The control moves from 8 to 9 under refinement. On the `thin` centered pulse grid even three settings fail at 5. These boundaries can depend on the numerical preparation. The `full` centered contrast still changes sign, and the energy-independent `fifth_floor` is $1.659\times10^{-5}$ centered and $2.337\times10^{-5}$ displaced.

### What an unrestricted free tail can change

For $H=512$ use $\alpha=0$ and `matched=-1`. This separately minimizes field energy at fixed **unreduced** vacuum-subtracted responses. Appending vacuum above $H$ gives an upper estimate. To extend the dual lower estimate to infinitely many independent free levels, use $c=2\pi^2(1+1/H)^3/(L/2)^3$ and $r=\sum_j|v_j|$. For $n>H$, the window obeys $|S(1\pm n)|\le c/n^3$, so $W_n,|h_{nj}|\le c^2/n^5$. The check $c^2r<H^8/2$ ensures $D_n>n^3/2>|g_n|$. Rationalizing the support formula bounds the omitted loss by

$$
 \sum_{n>H}\frac{|g_n|^2}{2D_n}
 \le \frac{c^4r^2}{12H^{12}} .
$$

This is `tail` in [the alternative spectra](imitation.csv). Numerical optimizer and input errors are separate. The entire free vacuum contributes about **1.68807** in raw $U$ units, computed through 32768 with omitted contribution below $5.3\times10^{-11}$ by the same large-frequency estimate applied to $S(1+n)$. A common vacuum cancels in the contrasts. Its counting noise remains. For example, at weak coupling a difference of $2\times10^{-5}$ against that background would require of order $1.688/[\lambda^2(2\times10^{-5})^2]$ independent trials even for a one-standard-deviation comparison to a known mean, ignoring systematic errors.

The fits describe separate possible free-field preparations at second order. They do not reproduce the pump dynamics, release work, higher moments or a single common mechanism for all controls. Time-dependent detector parameters, cross-level correlations and different field content require separate tests. The high-frequency freedom in this comparison gives no evidence that the interacting pump produced those levels.

## Replay

Run `python3 -IB detector.py` here with Python 3.10 or newer to check both tables from [moments](moments.csv), [release energies](release.csv) and saved dual vectors. `--extended` repeats a damped Newton solve with NumPy and checks its results against the files. `--write` regenerates both tables. Alternative fits cover three-level `B10b` preparations at $T=0.15$. The analytic inequalities hold under the stated assumptions. Fit classifications use floating-point agreement of primal constructions and dual bounds, without interval certification or continuum error bars.
