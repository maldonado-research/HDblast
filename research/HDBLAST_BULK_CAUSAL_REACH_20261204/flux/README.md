# Can incoming bulk radiation heat a shell whose potential stays high?

Starting from radius 120, the inherited electromagnetic field can carry energy in either direction. Its flux also changes the exterior mass in the shell's gravitational equation. Accounting for both effects gives a limit even if an external emitter continues supplying waves. As long as the scalar potential remains fixed, the total radiation-like density stays below **$1.063\times10^{-8}$ times the potential** on all four expanding starts under the inherited fluid assumptions. A radiation majority would require that ratio to reach at least one. Allowing the potential to decrease gives a separate result. Spending at least **92.90% of it** is necessary for a radiation majority throughout one e-fold of expansion, even with signed Maxwell exchange.

## Matching the measured wall and allowing subsequent influx

Use shell proper time $t$, $H=\dot a/a>0$, and $N=\log(a/a_0)$. The gauge fields on the wall are $X=I+O$, $Z=I-O$, with $I,O$ the characteristic amplitudes of the incident and outgoing bulk fields in the wall's frame. Their signed energy flux and normal pressure are $J=I^2-O^2=XZ$ and $P_n=I^2+O^2-B^2/2$. The magnetic field $B$ is the same wall value that enters its sheet energy. The inherited two-copy junctions and field equation give

$$
\dot\rho=2J-3H(\rho+p),\qquad
\dot\mu=-4a^4\big[P_n H+(1+\rho)J\big],\qquad
\frac{d(a^2B)}{dt}=2aX,\qquad
H^2=\rho(2+\rho)+\frac{\mu}{a^4}-a^{-2}.
$$

Here $\mu$ is the mass at the wall and $\rho,p$ exclude the constant wall tension. These relations keep the effects of radiation returning from the shell, negative normal magnetic pressure, and the changing mass. They require the project's round-shell geometry and homogeneous isotropic Maxwell stress. New angular components, continuing other bulk stresses, a change in the junction equations, or evolution through negative mass need their own analysis. [$I,O,B$ and junction implementation](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp) · [Prior test of live mass and wall continuity](../../HDBLAST_CONTRACTING_CONTINUATION_20261203/validity/README.md)

First take $\rho=V+R+D+K$ and $p=-V+R/3+K$. The potential density $V=0.111$ stays fixed. $D$ is the inherited neutral oscillator's dust density after averaging, with $D'=-3D$, where primes denote $d/dN$. $K$ is the kinetic energy of the scalar. The bound uses $K\ge0$ and its stiff equation of state. $R$ counts the combined radiation-like sheet stress, any massless particles and any thermal bath. An arbitrary absorption process inside this radiation-like sector may redistribute its energy. At each starting point $R_0$ is the small measured sheet density $k(X_0^2+B_0^2)/2$, and the original calculation has produced zero charged daughters. The sum reconstructs the recorded density and pressure to within $5\times10^{-17}$. The theorem grants a prospective channel for direct heating while retaining the full wall and mass balances. [Starting data](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json)

## A bound that includes flux of either sign

Write $b=\rho-V$, $u=\mu/a^4$ and define

$$
M=\mu+a^4\big[2(1+V)(R+K)+b^2\big],\qquad
L=\frac{M}{a^4}+B^2.
$$

Differentiating $M$ with the wall and mass equations cancels the explicit $J$ terms. The dust dilution gives $M'=-4a^4[P_n+b^2-bD/2+(1+\rho)K]$. Negative magnetic pressure could raise $M$ if $B$ were regarded as a freely prescribed source. Faraday's law instead fixes $B'=-2B+2X/(aH)$. Substituting into $L'$ and completing the square gives the identity

$$
L'=-4M/a^4-2\big[1-(aH)^{-2}\big]B^2
   -2\big[X-B/(aH)\big]^2-2Z^2
   -4\big[b^2-bD/2+(1+\rho)K\big].
$$

Since $0\le D\le b$, the last bracket is nonnegative. On a nonnegative-mass branch $M\ge0$. The Friedmann constraint and $\rho\ge V$ give $(aH)^2\ge a^2 V(2+V)-1$. At all four starts this guarantees $aH>58$, and the lower bound grows with $a$. As a consequence $L$ decreases throughout every continued regular expanding solution in this class. More precisely $L'\le[-2+2/(aH)^2]L$. Integrating the preceding geometric lower bound yields

$$
\frac{R(N)}{V}\le\frac{L_0}{2(1+V)V}\,e^{-2N}
\left[1+\frac{1-e^{-2N}}{a_0^2 V(2+V)-1}\right].
$$

At the eightfold center and positive half-angle endpoints the initial ceilings are $7.534\times10^{-9}$ and $1.063\times10^{-8}$, respectively, rounded upward. By one e-fold both are below $1.439\times10^{-9}$. A sufficiently strong pulse could violate the assumed positive-mass evolution. The statement concerns how much radiation can be stored while staying on that branch. A pulse triggering the release of the potential would also change the energy accounting. [All four endpoints and numerical controls](results.json) · [Bound for a broader matter equation of state and earlier radii](../matter/)

The two eightfold runs had already received cumulative incident proper energies of 1.3485 and 1.4677 per unit solid angle before radius 120, with outgoing energies of 0.4528 and 0.5668, respectively. Those gross integrated fluxes were measured when the size and redshift were changing. Energy surviving into the starting state is already counted above. The parent oscillator is a source on an entire tube in a finite collar and has no separate gravitational junction. A pulse from a localized source deeper in the bulk would have to solve its own gravitational and propagation problem. [Source energy and normalization](../../HDBLAST_POLARIZATION_EMITTER_20261203/live/README.md)

## How much potential must be released if the emitter keeps supplying waves?

Allow the potential $W$ to decline from $V_0=0.111$. It continues to have pressure $-W$. Permit arbitrary energy exchange between the wall's other components, which have nonnegative densities and individually nonnegative enthalpies $\rho_i+p_i$. Define $G=u+\rho(2+\rho)+B^2$. The same junction and Faraday equations give exactly

$$
G'=-4u-6(1+\rho)(\rho+p)-2\big[1-(aH)^{-2}\big]B^2
    -2\big[X-B/(aH)\big]^2-2Z^2.
$$

The derivative contains the total enthalpy, so no separate prescription for the vacuum release rate is needed. $G$ cannot increase during any pre-majority expansion with $aH\ge1$. Now suppose a radiation component with pressure $R/3$ supplies at least half the total non-tension density throughout an interval of length $n$ in log radius, possibly beginning later than $a_0$. In that interval $6(1+\rho)(\rho+p)\ge8(1+\rho)R\ge2\rho(2+\rho)$, yielding $G'\le[-2+2/(aH)^2]G$.

Let $w$ be the residual potential at the end of the interval and $U=4w(1+w)$. If $w\le w_c=\sqrt{1+2/a_0^2}-1$, a fraction at least $1-w_c/V_0$ of the potential has already been spent. Above this threshold, monotone $W$ and $\rho\ge W\ge w$ ensure $aH>1$ even before radiation reaches half. During the majority interval, $\rho\ge W+R$ and $R\ge\rho/2$ imply $\rho\ge2w$, so $(aH)^2\ge a^2U-1$. Its starting radius is at least $a_0$. Integrating from the beginning of that interval, and using $G_{\rm end}\ge U$, gives

$$
U\le G_0e^{-2n}\left[1+\frac{1-e^{-2n}}{a_0^2 U-1}\right].
$$

The right-hand side decreases with $U$. Write $c=G_0e^{-2n}$ and $d=a_0^{-2}$. The positive root bounding $U$ from above is $U_+=[c+d+\sqrt{(c+d)^2-4cde^{-2n}}]/2$. Including the low-$w$ case, the residual potential satisfies $w\le\max(w_c,[\sqrt{1+U_+}-1]/2)$. This is a necessary condition for smooth solutions or convergent limits of regular ones. Attainment and a mechanism that produces release remain open.

| Length of radiation-majority interval | Minimum fraction spent from the radius-120 potential, allowing Maxwell exchange |
|---:|---:|
| 0 (first majority) | Approximately 50% |
| 0.5 e-fold | 80.97% |
| 1 e-fold | 92.90% |
| 2 e-folds | 99.01% |

Listed positive-duration percentages are rounded downward to 0.01 percentage points across the four endpoints. For comparison, the earlier no-import wall-fluid bound gives 93.23% at one e-fold. This calculation allows external Maxwell forcing of either sign, even while the wall releases its potential. It shows that such forcing cannot substantially lower the required expenditure on this branch. [Earlier closed-fluid calculation](../../HDBLAST_PLATEAU_ENERGY_RELEASE_20261204/budget/) · [Mixed-source evaluation](drain.py)

## Checks

The code differentiates the fixed-potential identity independently at 18 signed rational states using exact fractions. A forced integration with both signs of net flux and both signs of normal pressure checks its integrated balance. A second integration simultaneously drains the potential into radiation, imposes signed Maxwell forcing and tests the $G$ balance during a radiation majority. Both retain positive mass and $aH>1$. The two ledger errors relative to their initial values are below $10^{-13}$. An independent quadrature of the expansion correction and an implicit root solve check each reported expenditure bound. These controls use manufactured wall stresses to test the conservation identities. An actual bulk source producing particular wall fields requires its own solution. [Implementation](check.py) · [Control outputs](results.json)
