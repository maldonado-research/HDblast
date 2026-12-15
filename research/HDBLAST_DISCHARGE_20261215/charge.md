# How much charge must leave?

[Study guide](README.md) · [Transfer in time](timing.md) · [45 histories](floors.csv) · [90 target tests](targets.csv)

## Energy as a function of entropy and charge

Use the [charged bath thermodynamics](../HDBLAST_THERMAL_BATH_20261215/charge.md) at leading order. In a fixed comoving volume divide all energies by the total available energy. Take the exit to be fast enough to ignore expansion work. Equivalently hold the total radiation-scaled budget fixed for the calculation. We assume homogeneous equilibrium fluids, a coherent scalar of negligible entropy, no initial visible radiation, no outside energy source and no other entropy sink. The hidden normalization $C$ stays fixed. The visible gas has $g_v=106.75$ and negligible chemical potentials.

Let $b$ and $v$ be the hidden and visible energy shares. Take the entropy of a neutral hidden fluid at $b=1$ as the entropy unit. In these units let $s$ be hidden entropy and $P(v)$ visible entropy. Write $n$ for physical hidden charge density and $s_{\rm phys}$ for physical hidden entropy density. Since $n/s_{\rm phys}=\sqrt{3}\,q/(\pi r_J)$ at fixed current normalization $r_J$, we can measure the comoving charge in units such that $Q=qs$. This $Q$ denotes charge throughout this study. We use the earlier drag coefficient only as a history label.

$$
 s=\left(\frac{b}{1+2q^2}\right)^{3/4},\qquad
 P(v)=\gamma v^{3/4},\qquad
 \gamma=\left(\frac{g_v}{45\pi^2 C}\right)^{1/4}.
$$

Eliminating $q$ gives a useful expression for the hidden energy and its conjugate variables,

$$
 b(s,Q)=s^{4/3}+2Q^2s^{-2/3},\qquad
 T_h=\frac43s^{1/3}(1-q^2),\qquad
 \mu=4q s^{1/3},\qquad
 T_v=\frac{4v^{1/4}}{3\gamma}.
$$

Thus $db=T_h ds+\mu\,dQ$. All three intensive quantities are scaled to the chosen units. We use the branch $0\le Q\le s$. At $Q=s$ the zero-temperature expression is only a generous formal limit of the equations. It lies outside a controlled high-temperature expansion. The term $2Q^2s^{-2/3}$ costs energy even when the charge is invisible to ordinary particles.

Let $\beta$ be the bath share at the end of acceleration, $t_e=q_e^2$ the squared charge parameter then, $S=[\beta/(1+2t_e)]^{3/4}$ and $U=\sqrt{t_e}\,S$. The initial label $q_0$ at the earlier shell match generally differs from $q_e$. We assume any net charge lost can disappear through charge-changing reactions, or be accepted without additional energy, entropy or chemical cost. These are favorable assumptions. An actual conserved current needs a specified receiver, and its thermodynamics could change the problem.

## 1. Keeping all the charge

At fixed $Q$, $b$ increases with $s$ on this branch and $b\ge3Q^{4/3}$. Suppose the hidden fluid retains fraction $r$ of its initial charge. Even if the full energy is available, the final state requires

$$
 s\ge rU,\qquad s+\gamma[1-b(s,rU)]^{3/4}\ge S .
$$

The left side of the second condition is concave where $b\le1$, since $b$ is convex and the visible entropy is increasing and concave in its own energy. At $s=S$ the inequalities hold. The least allowed $s$ is $rU$ if that works, otherwise the first root up to $S$. This gives an endpoint bound irrespective of the schedule. We solve it with $r=1$ in [the table](floors.csv). A value of 1 in **final_t_held** flags the formal extremal limit.

There is also a continuous check for $r=1$. At fixed charge,

$$
 \frac{\partial s}{\partial b}=\frac{3s^{-1/3}}{4(1-q^2)}\ge\frac34 b^{-1/4}.
$$

Extracting energy from $\beta$ down to $b$ therefore costs at least $\beta^{3/4}-b^{3/4}$ of hidden entropy. The final visible entropy must pay that cost. For $\beta\ge.195$ and $C\ge1000$ the least allowed $b$ from $b^{3/4}+P(1-b)\ge.195^{3/4}$ implies $\Delta N_{\rm eff}\ge.31915$ even before using the specific charge.

## 2. Inverting the bound at a specified radiation target

Use the [earlier conversion to neutrino units](../HDBLAST_THERMAL_BATH_20261215/exit.md), with no later hidden heating, standard visible entropy dilution and relativistic final species,

$$
 B=\frac47(10.75)(10.75/106.75)^{1/3},\qquad
 \Delta N_{\rm eff}=B\,b/(1-b),\qquad h=\frac{d}{B+d}.
$$

The target $\Delta N_{\rm eff}\le d$ requires $b\le h$. If $h\ge\beta$, the isolated fluid already passes. Otherwise one can test $b=h$. At a fixed retained charge, a feasible state at a smaller energy and the feasible state at $s=S$ bracket a feasible state at $h$ by concavity and continuity.

Let $a=\max(0,S-P(1-h))$. If $a>h^{3/4}$ even full discharge cannot suffice. Otherwise set

$$
 s_*=\max\{a,(h/3)^{3/4}\},\qquad
 W(E,s)=E s^{2/3}-s^2,\qquad
 r_{\max}=\min\!\left(1,\frac{\sqrt{W(h,s_*)/2}}{U}\right).
$$

Indeed $W(b,s)=2Q^2$ and $W(h,s)$ decreases with $s$ from the extremal endpoint. Thus the **minimum fraction of comoving charge removed** is $1-r_{\max}$ for the relaxed endpoint problem. The formula assumes $U>0$, as in all tested rows. A monotone net decay law $d\ln Q/d\tau=-\Gamma$ requires integrated rate at least $-\ln r_{\max}$. The charge and work minima in [the target table](targets.csv) are separate necessary conditions. The path used to minimize work is allowed to discharge fully.

## 3. A bound independent of the starting charge

For **any** starting charge in these equations with $\beta\ge b_0=.195$ and $C\ge1000$, reaching .20 requires removal of **more than 53.4%** of the comoving charge. Reaching .10 requires removal of **more than 72.7%**. This covers the continuous range of charge, including values between the simulations. If the target is impossible the corresponding implication holds vacuously.

Here is a sign certificate for the two cases. Suppose a fraction at least $r$ is retained. The final entropy $s$ at energy $h$ lies between $(h/3)^{3/4}$ and $h^{3/4}$. Since $(\beta/3)^{3/4}\le S\le s+P(1-h)$, monotonicity on the physical branch implies

$$
 W(h,s)\ge r^2W(\beta,S)\ge r^2 W(b_0,s+g)
$$

whenever $g\ge P(1-h)$. To make the last comparison, first increase the entropy argument to $s+g$ at fixed $\beta$, then lower the energy argument to $b_0$. Round $h$ upward to $u$ and take $g=w^3-z^3$ as given below.

| $d$ | $r$ | $u$ | $z$ | $w$ | Upper interval end $M$ |
|---:|---:|---:|---:|---:|---:|
| .20 | .466 | .06540386 | .41049316 | .57238126 | .130 |
| .10 | .273 | .03380750 | .33239156 | .54068745 | .083 |

On the containing interval $.03\le s\le M$, $(s+g)^{4/3}\ge b_0/3$. Consequently

$$
 A(s)=W(u,s)-r^2 W(b_0,s+g),\qquad
 A''(s)\le -2+\frac83 r^2<0 .
$$

The tangent at $s=z^3$ has positive slope in both cases, yet its value at $M$ is negative. This contradicts $A(s)\ge0$. The [integer arithmetic check](certificate.cjs) treats every listed decimal as a rational number. It verifies the interval, rounding, slope and sign by cross multiplication using $B^3=(43/7)^3(43/427)$ and $\pi>3.14159265$. The exact arithmetic applies to these inequalities, not to the upstream cosmological integrations.
