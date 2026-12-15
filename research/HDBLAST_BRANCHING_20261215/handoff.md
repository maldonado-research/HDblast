# Can the hidden interaction fade continuously?

[Study guide](README.md) · [Charged transitions](charged.csv) · [Simpler switches](switches.csv) · [Solver](evolve.cpp) · [Replay](replay.py)

**In this model, yes.** We find a continuous choice of force, charge production and heating that reaches a trial radiation target without discharging the original fluid. There is little room for continued heat transfer into that fluid. The interaction must be explained by a microscopic model before this can be treated as a cosmological prediction.

## Initial data and units

Start at the first end of sustained acceleration in the [charged histories](../HDBLAST_THERMAL_BATH_20261215/evolve.md). Use $\sigma=m_\phi(\tau-\tau_e)$, $x=a/a_e$, $y=H_{\rm phys}/m_\phi$, $E=Z^2+U^2$, and $W,V$ for the **hidden and visible** contributions to $x^4y^2$ respectively, including initial radiation. Then

$$
 y^2=E+(W+V)/x^4,\qquad Z'=-U,\qquad x'=yx.
$$

At exit $R=y_e$, $\beta=W_e/R^2$, $Z_e=R\sqrt{(2-\beta)/3}$, $U_e=R\sqrt{(1-2\beta)/3}$, $V_e=0$ and $x_e=1$. We join the [original](../HDBLAST_THERMAL_BATH_20261215/remap.csv) and [varied](../HDBLAST_THERMAL_BATH_20261215/variation.csv) endpoints to the [delayed results](../HDBLAST_DISCHARGE_20261215/delayed.csv) and [shell](../HDBLAST_SCALAR_POWER_20261214/match.csv) [matches](../HDBLAST_SCALAR_POWER_20261214/retimed.csv). The construction of $H_0$ at the shell match follows the [earlier solver](../HDBLAST_DISCHARGE_20261215/delayed.cjs). Use $t=q^2$, $G(t)=t/(1+2t)^{3/2}$ and

$$
 Q_e=\frac{g_{\rm old}}{3H_0}\sqrt{\frac{0.02^2 W_e}{2w_0}}\,
          \frac{G(t_e)}{G(t_0)},\qquad
 X_e=\sqrt{Q_e(1-2\beta)/(2\beta)}.
$$

Here $H_0,w_0,g_{\rm old}$ are in the old length units, and $X$ labels the scalar drive. The incoming scalar force at this instant divided by velocity in mass units is

$$
 d_e=3Q_eR\frac{(1+2t_e)X_e-3t_e}{(1-t_e)X_e}.
$$

For the 40 histories with $g_{\rm old}=0.30$ this gives 0.65589–0.74531. The prescribed late coefficient $d=0.01$ is much smaller. Simply choosing the hidden fraction at fixed total $d$ omits this large change.

## A continuous example that preserves the two balance laws

Continue the earlier force driven by the difference between the scalar drive and the chemical potential. Multiply its mobility by a nonnegative function $S$ that falls from one to zero. At the same time turn on visible drag $d(1-S)$. Define

$$
 Q=Q_e x^{-2}\sqrt{W/W_e}\,G(t)/G(t_e),\quad
 X=\sqrt{3Q/(2W)}\,x^2 U,\quad
 j=\frac{(1+2t)X-3t}{1-t},\quad
 F_h=y\sqrt{6QW}\,x^{-2} S j.
$$

The equations are

$$
 U'=Z-[3y+d(1-S)]U-F_h,\quad
 W'=2x^4 U F_h,\quad V'=2d(1-S)x^4U^2,\quad
 (\ln t)'=6yS j(1-j).
$$

With $\mathcal C$ and $\mathcal S$ the comoving hidden charge and entropy divided by their initial values, the [same thermodynamic relations](../HDBLAST_THERMAL_BATH_20261215/charge.md) give

$$
 (\ln\mathcal C)'=3yS j,\quad
 (\ln\mathcal S)'=3yS j^2\ge0,\quad
 \frac{G(t)}{G(t_e)}=\mathcal C^2(W_e/W)^{3/2},\quad
 \mathcal S=\left(\frac{W}{W_e}\frac{1+2t_e}{1+2t}\right)^{3/4}.
$$

In particular the charge source and the dissipated power have the **same** factor $S$. The entropy rate is linear in this factor because the mobility has changed. The identities follow by differentiating $G$ and $\mathcal S$ using $W'/W=4ySXj$. At the join $F_h=d_e U_e$. The visible gas gains energy with a nonnegative source. The total energy obeys

$$
 (x^4E+W+V)'=yx^4(4E-6U^2).
$$

Specify a fraction $\ell$ of the starting distance to the field minimum. As the field rolls down for the first time after exit, set $u=(1-Z/Z_e)/\ell$ and

$$
 S=(1-u)^2(1+2u)\quad (0\le u\le1).
$$

Before exit $S=1$. At $u=1$ set $S=0$ permanently. The value and first derivative match at both ends. The end condition is a one-time change and requires memory or an irreversible process. The width is relative to each endpoint. This is an imposed family, with no independently derived common field threshold or dynamical trigger. In the sampled transitions $U,Z,j$ stay positive and $0<t<1$.

### A second test after the transition

For a completed transition let $V_s$ be visible comoving energy at shutoff, $V_f$ the final value with all later decay visible and $\Delta_c=B_\nu W_f/V_f$. Suppose a constant fraction $b$ of decay **after** shutoff feeds hidden radiation without charge. At fixed total rate the hidden interaction is already off and the expansion is unchanged. The [split formula](branching.md) now holds with baseline $\Delta_c$ and effective fraction $b(1-V_s/V_f)$. The maximum late branch at trial target 0.10 is

$$
 b_{\max}=\frac{0.10-\Delta_c}{(B_\nu+0.10)(1-V_s/V_f)}
$$

when the numerator is nonnegative. Redirecting energy during the charged stage would also change the force and requires a new evolution.

| Field distance $\ell$ | $\Delta_c$ | Cases ≤ 0.10 | Cases ≤ 0.10 with 0.10% late return | Largest late return common to all, approximately |
|---:|---:|---:|---:|---:|
| 1% | 0.08123–0.08990 | 40 | 40 | 0.34148% |
| 2.5% | 0.08268–0.09153 | 40 | 40 | 0.28639% |
| 5% | 0.08520–0.09433 | 40 | 40 | 0.19155% |
| 7.5% | 0.08783–0.09725 | 40 | 38 | 0.09283% |
| 10% | 0.09059–0.10029 | 38 | 18 | infeasible |
| 20% | 0.10288–0.11370 | 0 | 0 | infeasible |

Only the strongest prior drag enters this table. The simple 5% choice with 0.10% late return gives at most 0.09729 extra units. Comoving charge rises by 4.62–4.77% and comoving entropy by 4.24–4.51% during that transition. Subsequent neutral heating can add entropy but leaves the comoving charge unchanged. The [fixed-budget charge bounds](../HDBLAST_DISCHARGE_20261215/charge.md) apply to a fast exit. Here the long subsequent oscillation stage changes the radiation-scaled energy through the trace above.

**Scale check.** For 5% the field moves 0.0356–0.0365 reduced Planck masses in $\sigma=0.0857$–$0.0876$. Applying the old [thermal estimate](../HDBLAST_THERMAL_BATH_20261215/bath.md) with coefficient 1000 gives

$$
 \frac{2\pi T_e}{m_\phi}=\left[\frac{32}{1000}
 \left(\frac{\bar M_4}{m_\phi}\right)^2 W_e
 \frac{(1-t_e)^4}{1+2t_e}\right]^{1/4}.
$$

This makes $T_e(\tau_s-\tau_e)=1.37$–$2.77$. At 1% the product falls to 0.275–0.555. A fast change helps the energy balance but leaves limited time for relaxation. Temperature alone does not fix the response time. A finite-frequency calculation of the driven bath is needed to justify the instantaneous force.

## Keeping only the incoming force at the join

For comparison, turn off charge production immediately, apply $F_h=d_e S U$ as **neutral** hidden heating and keep the same visible source. This matches the initial energy flow but drops the original relation between charge and heating. Take $S=e^{-\sigma/\tau_s}$, $S=(Z/Z_e)^{2n}$, or $S=1$ until the first $Z=0$ and zero thereafter. The power law turns back on during later oscillations. Its late contribution is included.

The power never exceeds one for these inputs. Until the first field zero $U>0$ because $U'=Z$ at any velocity zero. For $f=\sqrt E$ and total damping $D=3y+d_e S+d(1-S)$, $df/dZ=DU/f\ge3U$ as long as $|Z|\le Z_e$. If $f\ge Z_e$ until $Z=0$, then $f_e-Z_e\ge3\int_0^{Z_e}\sqrt{Z_e^2-Z^2}\,dZ=3\pi Z_e^2/4$, which fails for every input. If the crossing were postponed indefinitely, $Z$ must still approach zero since $U$ is integrable with bounded derivative and cannot tend to zero at positive limiting $Z$. Once $f<Z_e$, monotonicity keeps $|Z|<Z_e$.

| Profile | Parameter | Extra neutrino units | Of 40 at or below 0.10 |
|---|---:|---:|---:|
| Exponential | 0.01 | 0.08140–0.09007 | 40 |
| Exponential | 0.05 | 0.08647–0.09568 | 40 |
| Exponential | 0.10 | 0.09434–0.10444 | 16 |
| Exponential | 0.20 | 0.11610–0.12883 | 0 |
| Exponential | 1 | 0.57218–0.66765 | 0 |
| Power | $n=2$ | 0.15519–0.17524 | 0 |
| Power | $n=8$ | 0.09397–0.10439 | 16 |
| Power | $n=16$ | 0.08666–0.09605 | 40 |
| Power | $n=64$ | 0.08178–0.09052 | 40 |
| Until first field zero | — | 4.11128–6.57576 | 0 |

A switch at the first field zero illustrates the effect of matching. At fixed total rate 0.01 all 40 reached the target. With full incoming damping maintained until the same event, much of the scalar energy has gone into hidden heat before the visible interaction begins. Neither treatment derives what happens at a zero crossing.

## Computation and errors

[evolve.cpp](evolve.cpp) uses fourth-order Runge–Kutta in $\sigma$ for $\ln x$, unwrapped $\operatorname{atan2}(U,Z)$, $\ln(E/E_e)$, the **total newly produced** and **new hidden** comoving radiation divided by $E_e$, and the independent stress integral. It also accumulates fixed-rate profile weights or the charge variables. The two base steps are 0.04 and 0.02. Through the initial unit of time we reduce the step for exponentials by $\min(1,\tau_s)$ and powers by $1/n$. The charged transition uses a factor $\ell/2$ until shutoff. Bisection on partial steps locates events and the integrator splits steps at changes of law. Exponentials are truncated at 50 e-foldings or later. The largest relative change in the tracked nonzero outputs on halving the step was below $9\times10^{-8}$. On the fine grid the relative stress discrepancy was below $10^{-9}$ and both logarithmic bath identity discrepancies below $5\times10^{-12}$. Convergence is a diagnostic, not a proof of numerical error.

**Tail control with time-dependent damping.** After the cut $\sigma_c=3600$, every trial has scalar damping $d\le D\le D_+=0.75+3y_c$ with $d=0.01$. Indeed $y'=-3U^2-2(V+W)/x^4\le0$. Set $P=ZU$ and $A=E-dP$. Then

$$
 A'=-dA+(D-d)(dP-2U^2),\qquad
 dP-2U^2\le d^2 E/8.
$$

Since $A\ge(1-d/2)E$ and $x'/x\le y_c$, $x^4 A$ falls at least exponentially with rate $\lambda=d-(D_+-d)d^2/[8(1-d/2)]-4y_c>0$. The remaining comoving heat in both sectors together is bounded above by

$$
 \frac{1.5}{\lambda}\frac{1+d/2}{1-d/2}\,x_c^4 E_c .
$$

Using the computed states this is less than $3\times10^{-13}$ of the visible heat. This is an integral tail estimate only.

In [switches.csv](switches.csv) and [charged.csv](charged.csv), **visible**, **hidden_gain** and **visible_at_off** are in units of $E_e$. **b_eff** excludes the initial fluid, **delta** includes it, **K** is the inferred curvature magnitude before any late return. In charged.csv **parameter** is $\ell$, **excursion_M** uses reduced Planck units and **T_duration** uses $T_e$. **t_final**, **charge_ratio** and **entropy_ratio** describe shutoff. **max_after_010** is blank for an impossible target and **delta_after_001** assumes a 0.10% late return. Neither 0.10 nor 0.20 is an observational confidence bound.
