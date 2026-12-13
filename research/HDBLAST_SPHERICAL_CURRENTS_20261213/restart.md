# A finite test of the missing current

**Could the short wave make the same large descent if another wave were free to respond?** We can bound how much the current would have to change. This test uses the first crest and first dip of a pure harmonic 12 as reference points. It applies to a specified initial state at the crest. An evolution including harmonic 14 from contact can arrive at a different state.

Consider prescribing the pure-wave current through that descent and switching on the equation for the omitted positive harmonic 14 at the crest, initially at zero. With the bounds below, its electric coefficient would reach at least **55 times the size of the retained coefficient at the dip**. That large response is a warning against using a prescribed current. In a coupled calculation the short wave, the current or the dip itself can change.

There is a second conclusion that allows **arbitrary signed currents**. To keep the omitted coefficient no larger throughout than the upper bound on the retained dip, while preserving the stated envelope, an integrated current discrepancy must exceed **51% of the net harmonic 12 current impulse**. Neither comparison measures heat or the energy of the shell.

## Common equations and hypotheses

Use conformal time $d\tau=ds/\alpha$ from the selected crest. Put $k_n=n/(a_0\lambda)$, $g=B\alpha u/\lambda$ and let $J_n$ include creation and conduction in the chosen unit mode. The comoving amplitudes satisfy
$$
 x_n'=k_n y_n,\qquad y_n'=(g-k_n)x_n-J_n.
$$
Take $4.69\le a_0\le4.71$, $452540941\le\lambda\le452540942$, $1.68\le g\le1.78$ and $y_{12}>0$ on $[0,T]$. Start $x_{14}=y_{14}=0$ and use the following ranges. Each row covers the corresponding cold and finite-width reference events. The letter $f$ is the share of the original magnetic energy assigned to 12. The long wave is absent even when $f=.001$.

| Pulse | $f$ | $T$ | Lower $y_{12}(0)$ | Lower $x_{12}(0)$ | Upper bound on $y_{12}(T)$ |
|---|---:|---:|---:|---:|---:|
| 0 | 1 | 27280–27300 | .01349 | 8.96e−7 | .00199 |
| 1 | 1 | 25710–25730 | .01345 | 9.04e−7 | .00233 |
| 0 | .001 | 30080–30100 | .01352 | 8.89e−7 | .00151 |
| 1 | .001 | 28280–28300 | .01350 | 8.93e−7 | .00180 |

Write $Y$ for the final column, so $0<y_{\rm dip}\le Y$. These intervals were chosen after the numerical runs. The [checker](restart.py) tests event data and sampled ranges in [results.json](results.json). These checks do not certify continuous trajectories.

## The comparison

For $X_n=x_n/k_n$ and $a_n=k_n(g-k_n)$ the system is $X_n'=y_n$, $y_n'=a_n X_n-J_n$. Define $K_n(t,r)$ to be the homogeneous response in $y_n(t)$ to $X_n(r)=0$, $y_n(r)=1$. It satisfies

$$
 K_n(t,r)=1+\int_r^t a_n(v)\int_r^v K_n(w,r)\,dw\,dv.
$$

Successive substitution converges on a bounded interval, with term $j$ bounded by $\max|a_n|^j (t-r)^{2j}/(2j)!$. Here $a_{14}-a_{12}=(k_{14}-k_{12})(g-k_{14}-k_{12})>0$. Every term preserves the coefficient ordering. In particular,

$$
 1\le K_{12}(t,r)\le K_{14}(t,r)\le M=\cosh(T\sqrt{1.78k_{14}}).
$$

Let $H$ denote the free final $y_{12}$ starting from the crest and using the actual history of $g$. Replacing $g$ by its lower bound in the positive homogeneous system gives, for $d=1.68-k_{12}$ and $z=T\sqrt{k_{12}d}$,

$$
 H\ge H_*=y_{12}(0)\cosh z + d\,x_{12}(0) T\,\frac{\sinh z}{z}.
$$

Set $\rho=.7443$. For general signed currents define

$$
 D_J=\int_0^T [\rho\max(J_{12},0)-J_{14}]_+\,dr,\qquad [z]_+=\max(z,0).
$$

The response to an imposed source is linear for fixed $g$. Applying the formula along a trajectory is also valid if the source and $g$ depend on its fields. With $K_n=K_n(T,r)$,

$$
 \begin{aligned}
 -y_{14}(T)&=\int_0^T K_{14} J_{14}\,dr\\
 &\ge \rho\int_0^T K_{12} J_{12}\,dr-MD_J\\
 &=\rho(H-y_{\rm dip})-MD_J\ge \rho(H_*-Y)-MD_J .
 \end{aligned}
$$

The positive part in $D_J$ handles negative $J_{12}$ when replacing the larger kernel by the smaller one. The [spatial decomposition](closure.md) gives $J_{14}\ge\rho J_{12}\ge0$ for the **imposed pure** profile with a fresh, fixed-sign history and local physical maximum $\le .046 E_0$. Use the orientation $Z_{14}$ in that calculation. Thus $D_J=0$ in this replay. The comparison assumes no appreciable charges from the initial sign transient. A changed field can violate the current inequality.

## The longitudinal test and two ways to limit harmonic 14

The net impulse in 12 obeys
$$
 I=\int_0^T J_{12}\,dr\ge I_*=y_{12}(0)-Y+d\,x_{12}(0)T
$$
since $x_{12}$ cannot decrease here. For the imposed pure profile the unit gradient $G$ in the decomposition has $J_G=J_{14}/\sqrt6$. Retaining that electric component from zero with $y_G'=-J_G$ gives $|y_G(T)|\ge\rho I_*/\sqrt6$. This forced calculation requires the corresponding charge evolution for Gauss consistency. It assigns no initial charge and cannot reconstruct charge omitted before the crest.

If $|y_{14}(T)|\le Y$ only at the end, then $D_J\ge [\rho(H_*-Y)-Y]/M$. If $|y_{14}|\le Y$ throughout, then $|x_{14}(r)|\le k_{14}Yr$ and the signed omitted impulse is at most $C=Y(1+1.78 k_{14}T^2/2)$ by integration of the mode equation. Consequently $D_J\ge\rho I-C$ and $D_J/I\ge\rho-C/I_*$.

| Pulse | $f$ | Replay lower $-y_{14}(T)$ | Replay lower $\lvert y_G(T)\rvert$ | Endpoint cap lower $D_J$ | Throughout cap lower $D_J/I$ |
|---|---:|---:|---:|---:|---:|
| 0 | 1 | .151 | .0159 | .0154 | .540 |
| 1 | 1 | .130 | .0152 | .0156 | .517 |
| 0 | .001 | .199 | .0172 | .0151 | .576 |
| 1 | .001 | .167 | .0164 | .0153 | .554 |

All entries are rounded down. For a smooth mode, the electric coefficients use a profile of unit root mean square. A pointwise field maximum has a different normalization. The two final columns are alternatives to the imposed-current replay. They require no pointwise field cap or specific matter law. Other current directions, charge transport and the new spatial pattern can all contribute to $D_J$.

Run **python -I -B restart.py**. The checker uses exact rational numbers for the rectangular input ranges, eleven positive series terms for the lower bounds and a geometric majorant for the hyperbolic cosine tail. The model estimates apply to continuous equations under the explicit hypotheses. A numerical verification of a released trajectory would require separate time, momentum and spatial refinement.
