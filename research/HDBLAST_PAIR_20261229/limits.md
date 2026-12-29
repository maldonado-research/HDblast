# What the pulse forces and what it permits

[Bounds and controls](limits.csv) · [Verification](limits.py) · [Pulse samples](pulses.csv) · [Joint evolution](results.csv)

**Removing the offset still leaves a time-dependent spring.** The classical pump at rest would stay at zero. A quantum pump in its ground state has a position spread. This spread lets even the centered spring do work. At zero field coupling the excitation can be bounded from the pulse alone.

## Initial response of a correlated ground state

On the finite collection of multiplets use canonical coordinates in conformal time. Write

$$
 H_0=(P^2+Y^2-1)/2+h(Y),\qquad
 h(Y)=\tfrac12\sum_{ni}(\pi_{ni}^2+\omega_n^2q_{ni}^2-\omega_n),\qquad
 \omega_n^2=n^2+g^2Y^2.
$$

There are $n^2$ real oscillators in level $n$. Let $|0\rangle$ denote the interacting ground of $H_0$ with eigenvalue $G$. Along any given trajectory the generator is $H_0+\kappa V_d$, where

$$
 \kappa=R^2F,\qquad d=Rb,\qquad V_d=(Y-d)^2/2.
$$

Use $E=\langle H_0\rangle-G$. The drive energy $\kappa\langle V_d\rangle$ also gravitates during activation. At both ends the drive is zero, so final $E$ equals the full conformal work, column **H**. Neither nonnegative net work nor the inequalities below require monotonic energy transfer along the way. The proofs apply to the canonical operators at a finite level cutoff. A spatial box, a finite grid and a finite oscillator basis add numerical approximations.

Suppose $t=0$ is a transverse onset with $\kappa=a t^3+O(t^4)$, $a>0$ and $d=d_0+O(t)$. The leading state displacement in the interaction picture is $-i a t^4 V_{d_0}|0\rangle/4$. Squaring in the energy form gives

$$
 E(t)=\frac{a^2t^8}{32}\left(\langle Y^2\rangle_0+d_0^2\right)+O(t^9).
$$

Here $2\langle V_d(H_0-G)V_d\rangle_0=\langle[V_d,[H_0,V_d]]\rangle_0=\langle(Y-d)^2\rangle_0$, and the ground is even in $Y$. The coefficient is strictly positive even when $b=0$. This result concerns the initial departure. A later reversal can remove excitation.

The field share has a different onset. For an observable $O$ the first response is

$$
 i\int_0^t\kappa(s)\langle[V_{d(s)},O_0(t-s)]\rangle_0\,ds,
 \qquad O_0(u)=e^{iuH_0}Oe^{-iuH_0}.
$$

Two drive insertions first enter at order eight. Since $\dot h_0(0)=\{P,\partial_Y h\}/2$, the first commutator derivative contributes $-(Y-d)\partial_Y h$. Stationarity of the pump dilation $(YP+PY)/2$ gives the virial identity below. Consequently

$$
 \begin{aligned}
 B&=\langle Y\partial_Yh\rangle_0=\langle P^2-Y^2\rangle_0
     =2(G-\langle h\rangle_0)+1-2\langle Y^2\rangle_0,\\
 \langle h\rangle_t-\langle h\rangle_0&=-aB t^5/20+O(t^6).
 \end{aligned}
$$

At positive $B$, the subtracted field share initially falls while total excitation rises. The pump kinetic and harmonic share cancels this fifth-order term. This is rearrangement of correlations in the interacting ground. It cannot be read as emission of negative-energy particles.

For $O=q_{ni}^2$, the first two derivatives commute with $V_d$. The third derivative contains $-2g^2\{Y,P\}q_{ni}^2$, giving $i[V_d,O_0'''(0)]=4g^2(Y-d)Y q_{ni}^2$. Thus

$$
 \langle q_{ni}^2\rangle_t-\langle q_{ni}^2\rangle_0
 =\frac{ag^2}{210}\langle Y^2q_{ni}^2\rangle_0\,t^7+O(t^8).
$$

These expansions assume enough regularity on the active side for the indicated ground moments and short-time commutators. They are local at fixed cutoff. In particular a change in a field variance, a change in its energy share and net work begin at distinct orders.

## Upper bounds without solving the driven wave equation

Let $y=\sqrt{2E}$, $v(t)=\int_0^t y(s)ds$, $m_j=\langle Y^j\rangle_0$. The real positive ground wave function $\phi$ gives the ground-state transform

$$
 2E=\sum_j\| (\partial_j-\partial_j\log\phi)\psi\|^2 .
$$

The sum is over pump and all field coordinates. Substitute $\psi=\phi f$ and integrate by parts using $H_0\phi=G\phi$ to obtain it. In a real multiplication operator's current, replacing $P$ by $-i(\partial_Y-\partial_Y\log\phi)$ leaves the real part unchanged. Since

$$
 E'=-\kappa\operatorname{Re}\langle (Y-d)\psi,P\psi\rangle,
$$

Cauchy–Schwarz gives $|y'|\le\kappa\|(Y-d)\psi\|$. The same argument applied to $\langle(Y-c)^2\rangle$ gives $|\partial_t\|(Y-c)\psi\||\le y$ for every constant $c$. One can regularize the square roots and then pass to zero at a vanishing norm. Integrate with $c$ fixed at the value of $d$ at the evaluation time. This yields

$$
 y'\le\kappa(\sqrt{m_2+d^2}+v),\qquad v'=y,\qquad y(0)=v(0)=0 .
$$

For a cell of width $l$, area $k=\int\kappa$, and $D_c=\max|d|$, take $y_+=(y+k[v+\sqrt{m_2+D_c^2}])/(1-lk)$, $v_+=v+l y_+$. The cell supremum of $y$ obeys that bound by integration when $lk<1$. Then **H_ceiling** is $y_+^2/2$ at the end.

The ground return probability obeys

$$
 |\langle0|\psi\rangle|^2\ge\cos^2\min(\Theta,\pi/2),\qquad
 \Theta=\int\kappa\sqrt{(m_4-m_2^2)/4+d^2m_2}\,dt .
$$

Resolve the state along the ground and its orthogonal complement. The derivative of the overlap angle is bounded by the off-diagonal norm $\kappa\|(V_d-\langle V_d\rangle_0)|0\rangle\|$. The cross covariance of $Y$ and $Y^2$ vanishes by parity. This gives **angle_ceiling** and **overlap_floor**. In particular the change of any field-event probability from its ground value cannot exceed $\sin\min(\Theta,\pi/2)$, by the trace distance of the joint pure states.


## What can a free pump imitate?

Allow a free quantum pump with the same unperturbed frequency, an arbitrary deterministic linear force and a time-dependent spring $\kappa$. A force changes only the means. Write $C=(\langle Y\rangle^2+\langle P\rangle^2)/2$, column **center**. For a vacuum start the excess work $H-C$ (**residual**) in this alternative is entirely squeezing. This subtraction can also be applied to the joint run as a test statistic. Its value there includes changes in correlations and in the field.

Let $u=c-is$ solve $u''+(1+\kappa)u=0$, $u(0)=1$, $u'(0)=-i$. Set

$$
 \alpha=e^{it}(u+i u')/2,\qquad \beta=e^{-it}(u-i u')/2 .
$$

The Wronskian gives $|\alpha|^2-|\beta|^2=1$. The vacuum covariance propagates by $S S^{\mathsf{T}}/2$ with columns of $S$ equal to $(c,c')^{\mathsf{T}},(s,s')^{\mathsf{T}}$. Thus its excess energy is $|\beta|^2$. Since $\beta'=i\kappa(\beta+e^{-2it}\alpha)/2$, its diagonal term only rotates the phase. Integrating the resulting bound on $(\operatorname{arsinh}|\beta|)'$ gives, for **any duration** and either sign of spring modulation,

$$
 |\beta|^2\le Q=\sinh^2(I/2),\qquad I=\int|\kappa|\,dt.
$$

The pulse area $I$ is **K** in limits.csv. In results.csv **K** instead denotes harmonic pump energy. The bound $Q$ is **all_ceiling**.

### Short nonnegative pulses

Take $\kappa\ge0$ supported within an interval of length $D\le1$ with $DI<\cos D$. For vacuum energy we can reset the clock to this interval since rotations preserve vacuum. The integral equation

$$
 u(t)=e^{-it}-\int_0^t\sin(t-r)\kappa(r)u(r)\,dr
$$

implies $0<c\le\cos t$, $0\le s\le\sin t$. Up to any first zero of $c$, its lower bound is $\cos D-DI>0$. While $s\ge0$, its derivative is at least $\cos D-DI>0$ using $s(r)\le r$. Thus the claimed inequalities persist and $|u|\le1$. Integrating $\beta'=i\kappa u e^{-it}/2$ yields

$$
 \frac{I^2}{4}(\cos D-DI/4)^2 \le |\beta|^2\le I^2/4 .
$$

For the lower bound, project $\int\kappa e^{-2it}dt$ onto phase $-D$ and bound the error of replacing $u$ by $e^{-it}$. The error is at most

$$
 \int_{r<t}(t-r)\kappa(r)\kappa(t)\,dr\,dt
 =\int_0^D L(x)[I-L(x)]\,dx\le DI^2/4,\qquad L(x)=\int_0^x\kappa .
$$

The columns are **sq_floor** and **short_ceiling**. For $b=0$ this gives a strictly positive final excitation for every such nonzero free pulse.

For the particular offset $d=R|b|$ choose the sign of the mean $m$ accordingly. Here $J=\int\kappa d$. The retarded sine solution from any point in the interval is positive by the same proof. Hence $m\ge0$ and $m''+m=\kappa(d-m)$ gives $m(t)\le\int_0^t(t-r)\kappa(r)d(r)\,dr\le DI d(t)$. Since $d(r)$ increases and $\int_r^D(t-r)\kappa(t)\,dt$ decreases, their covariance under weight $\kappa/I$ is nonpositive. This follows by integrating the product of their differences at two independent points. Therefore $\int\kappa m\le DI J/4$. Project the positive forcing $\kappa(d-m)$ onto the middle phase of its interval to obtain

$$
 \tfrac12 [J(1-DI/4)\cos(D/2)]^2\le C\le J^2/2 .
$$

These give **disp_floor** and, adding the squeeze upper bound to $J^2/2$, **free_ceiling**. The displacement bound uses the specified offset. The squeeze bounds allow arbitrary deterministic offsets.

### Equal initial pump covariance

One can remove both the vacuum assumption and the need to read the field energy. Start the alternative with the measured initial pump covariance $\operatorname{diag}(m_2,p_2)$ and zero means. The real stationary state has zero symmetrized cross moment. Let $N_0=(m_2+p_2-1)/2$, $A_0=(m_2-p_2)/2$ and $N_f=\langle P^2+Y^2-1\rangle_f/2$. The gain in energy of centered fluctuations is $\Delta=N_f-C-N_0$ (**var_gain**). The linear canonical transformation of $(Y+iP)/\sqrt2$ has coefficients of moduli $|\alpha|,|\beta|$. Taking the initial moments $\langle a^\dagger a\rangle=N_0$ and $\langle a^2\rangle=A_0$ gives

$$
 \Delta\le(1+2N_0)Q+2|A_0|\sqrt{Q(1+Q)}
$$

(**var_ceiling**). No Gaussian state assumption enters.

A sharper **early_ceiling** uses the full duration $T$ **from covariance calibration to measurement**, including free rotations. If $T\le1$, $TI<\cos T$, $\kappa\ge0$ and $p_2\ge m_2$, then

$$
 \Delta=2m_2|\beta|^2+\tfrac12(p_2-m_2)(s^2+s'^2-1)\le m_2 I^2/2 .
$$

Indeed $s,s'\ge0$ over the full interval, hence $(s^2+s'^2)'=-2\kappa ss'\le0$. In this regime placing the entire area in a narrow kick at calibration approaches the upper bound. This test allows every nonnegative spring shape of the stated area and duration and any deterministic force.

### Unobserved force fluctuations

For mixtures of displacements the preceding gain caps need not hold. For a **fixed spring history** one still has

$$
 \operatorname{Var}(Y_f)\ge m_2 c(T)^2+p_2s(T)^2 .
$$

The output covariance is $S\operatorname{diag}(m_2,p_2)S^{\mathsf{T}}$ plus the positive semidefinite covariance of the conditional means. This assumes a common initial covariance in every branch, as for external force noise independent of the pump preparation. The lower enclosure is **mix_floor**, compared with **varY**. Correlated preparations, random springs, other Hamiltonian terms or an open pump with losses fall outside this test. None of the exclusions singles out a unique interaction or a higher-dimensional origin.

## Numerical implications at the end of the pulse experiment

The following comparisons use source B. The wider two-level row also changes the physical cutoff. These are simulations with calibrated initial moments and recorded pulse areas.

| Run | $H-C$ | $I^2/4$ | $\Delta$ | Early ceiling | $\operatorname{Var}Y$ | Mixture floor |
|---|---:|---:|---:|---:|---:|---:|
| B0b1_base | 0.261252 | 0.276178 | 0.261252 | 0.276178 | 0.257487 | 0.257486 |
| B3b1_base | 0.409407 | 0.276076 | 0.310814 | 0.273919 | 0.257304 | 0.264273 |
| B6b1_base | 0.537339 | 0.276422 | 0.403311 | 0.282179 | 0.268169 | 0.276043 |
| B10b1_base | 0.552709 | 0.276905 | 0.437625 | 0.293718 | 0.283646 | 0.288638 |
| B10b0_base | 0.273906 | 0.265679 | 0.240076 | 0.281811 | 0.257671 | 0.271357 |
| B10b1_wide | 1.303097 | 0.278701 | 0.739145 | 0.337669 | 0.355673 | 0.383976 |

* At $g=10,b=1$ on the base grid, a vacuum free pump would require $I\ge2\operatorname{arsinh}\sqrt{H-C}\simeq1.376$ even with arbitrary duration and either sign. The simulated area is 1.05243. For a covariance-matched pump, the any-duration cap is 0.414338. The observed numerical gain exceeds even this looser cap. In the wide two-level row the any-duration cap rises to 0.801463 and the gain lies below that cap. The early test still separates the models.
* Every centered run has $I<1.04$ and $D<0.47$. A vacuum free pump under any nonnegative spring meeting those limits can leave at most 0.2704 in squeezing. The base centered $g=10$ case exceeds that bound, while $g=6$ yields only 0.265592. The calibrated early test does **not** reject the centered $g=10$ alternative.
* With matched spring histories, the position variance falls below the force-mixture floor by more than 0.0009 in all 35 coupled rows. The five zero-coupling controls clear that floor by less than 0.00001. These rows include numerical refinements of the same experiment. For B10b1, varying the pump grid, box, pair basis, time step and shell resolution separately leaves the deficit near 0.00499 at one level. The larger two-level basis changes the size of the effect substantially. No limit as the number of field levels increases is inferred.

### Reproduction and numerical scope

Run `python3 -IB limits.py` to check the table with the standard library. Add `--extended` for the SciPy controls, or `--write` to regenerate the full table.

1. The bounds use exact decimal samples with $R,F$ linearly interpolated separately, integrating $R^2 F$ and $R^3 F$ exactly. Include the zero sample on either side of the positive support in $D$. Use rational arithmetic, outward rounding at $10^{-15}$ for square roots and intermediate enclosures and at $10^{-12}$ for reported bounds. The degree-ten Taylor polynomial bounds cosine from below here. For $I\le2$ the tail of $\cosh I$ after degree 22 is bounded by twice the degree-24 term.
2. To enclose $S$, rescale each cell to $x\in[0,1]$, with $\lambda(x)=1+\kappa$, $\lambda\le W$, width $l$. A column solves $z=z_0+l x p_0-l^2\int_0^x(x-r)\lambda(r)z(r)\,dr$. Substitute the free linear term once in the integral and integrate the cubic coefficient exactly. With $Z=(|z_0|+l|p_0|)/(1-l^2W/2)$ bounding $|z|$ on the cell, the remaining double integral is bounded by $l^4 W^2 Z/24$ in position and $l^3 W^2 Z/6$ in conformal-time derivative. Propagate the incoming error radii through the absolute values of the cell matrix entries and enlarge $Z$ using those incoming radii as well.
3. Independently evolve $S$ and the forced means with cubic interpolation of $R,F$ and nonnegative clipping of $F$. In the vacuum controls use $V=(SS^{\mathsf{T}}+\mathbf{1})/2$ and the Gaussian return probability $\exp(-z^{\mathsf{T}}V^{-1}z/2)/\sqrt{\det V}$ for the final mean vector $z$. Halving the maximum solver step changes each diagnostic by less than $10^{-8}$. Across five controls the joint solver and cubic replay differ by less than $2\times10^{-7}$ in energy and $10^{-8}$ in return probability. At B0b1_base the replay separates displacement energy 3.327658 from squeezing energy 0.261252. At B0b0_base the latter alone gives 0.261490.
4. For an initial-state check, $g\partial_g h=Y\partial_Y h$ implies $B=g\,dG/dg$ by Feynman–Hellmann. The **FH** column uses two extra ground solves at $g\pm0.001$ for each nonzero coupling on the one-level base grid. The largest absolute difference from **virial** is $1.04\times10^{-5}$ after rounding up. Finite bases change with $g$, and discretization affects the virial identity.

The rational enclosures hold conditional on the supplied ground moments and piecewise linear histories. They do not enclose the error of the original shell interpolation, the numerical quantum state or the effective Hamiltonian. The numerical comparisons are therefore model tests with finite resolution. They provide no evidence by themselves of thermalization or an astronomical signal.
