# How fast must the plateau release its energy?

With the shell already expanding through radius 120, a uniform decay rate of approximately **1.478 times its initial expansion rate** puts half the shell's non-tension energy in newly produced radiation by the time its radius grows by a factor of $e$ (one e-fold). Reaching a pressure-to-density ratio of 0.32 by the same deadline requires a rate of about **3.840 times the initial expansion rate**. These are local sign-changing threshold values for the effective decay law below. A microscopic release mechanism would have to supply the rate, explain why it starts and predict what fields receive the energy. [Inputs](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Results for all four endpoints](results.json)

## Initial state and transfer law

Shell proper time, density and radius use the dimensionless units of the parent calculation. We use both expanding preparations on its fourfold and eightfold radial grids. The matching quantities are the endpoint radius $a_0$, expansion rate $H_0$, mass parameter $\mu$, non-tension density $e_0$ and pressure $p_0$. The original five-dimensional evolution had a time-dependent mass parameter. Here the exterior mass stays at its terminal value and the continuing bulk flux is set to zero. The endpoint value of $\dot\mu$ in the finest center run was $-0.02584$. Matching the constraint at that instant leaves the subsequent exterior evolution open. The two rates estimated above use this fixed-mass closure. [Parent study](../../HDBLAST_EMITTER_INTERFERENCE_20261203/README.md)

The constant-potential reservoir starts at $V_0=0.111$. We introduce a separate radiation density $r$ initially equal to zero and postulate a constant decay rate $\Gamma$ per unit proper time. The inherited neutral mode contributes dust $D\propto a^{-3}$, as in the averaged parent model with constant oscillator action and mass. The free scalar kinetic density is $K=\dot\phi_0^2(a_0/a)^6/2$. The tiny inherited sheet contribution is assigned radiation-like dilution $S\propto a^{-4}$ with pressure $S/3$. The newly produced fraction excludes this sheet energy. [Parent plateau and matter scaling](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.md)

$$
\dot V=-\Gamma V,\qquad \dot r+4Hr=\Gamma V,\qquad
e=V+r+D+K+S,\qquad p=-V+(r+S)/3+K.
$$

The same transferred energy enters the radiation account that leaves the vacuum account. As a result $\dot e=-3H(e+p)$. The closed geometry then obeys

$$
H^2=e(2+e)+\frac{\mu}{a^4}-\frac1{a^2},\qquad
\frac{\ddot a}{a}=e(2+e)-3(1+e)(e+p)-\frac{\mu}{a^4}.
$$

A free massless fluid has $p/e=1/3$. The threshold $p/e=0.32$ measures proximity to that equation of state. A temperature or time to thermal equilibrium requires particle species, energy scales and collision rates. The transfer is an imposed change to the effective model. The parent field equations on the flat plateau provide no value for $\Gamma$.

## Expansion through three transitions

For the eightfold center preparation $H_0=0.4839954$. The table gives $N=\log(a/a_0)$ at each transition. The first column of events records when $\ddot a$ changes from positive to negative. The radius is still increasing there. The turnaround occurs later, when $\dot a=0$ and $\ddot a<0$.

| $\Gamma/H_0$ | End of acceleration | Newly produced radiation reaches 50% | $p/e=0.32$ | First turnaround |
| ---: | ---: | ---: | ---: | ---: |
| 0.1 | 19.99397 | 19.99408 | 21.11559 | 41.28503 |
| 0.3 | 6.61604 | 6.61704 | 7.73818 | 15.62877 |
| 1 | 1.71201 | 1.72291 | 2.83906 | 7.03391 |
| 3 | 0.31853 | 0.33896 | 1.21634 | 4.86865 |
| 10 | 0.07144 | 0.07681 | 0.43752 | 4.25265 |

For $\Gamma/H_0=1$ the center shell reaches 50% at elapsed proper time 5.4813, $p/e=0.32$ at 20.5922 and a maximum radius of 136,135 at time 136,140. The source-free spectator follows $\dot\phi=\dot\phi_0(a_0/a)^3$. Its drift through turnaround has magnitude below $6.24\times10^{-7}$ across the 20 positive-rate cases. The drift is monotone, so both preparations stay inside the assumed force-free interval up to their first turn. This integral follows the actual changing expansion in each case. [Machine-readable histories at the transitions](results.json)

For $\Gamma=0$, the positive vacuum density yields $H\ge\sqrt{V_0(2+V_0)-1/a_0^2}>0$ throughout expansion. All inherited densities dilute. Bounding their enthalpy by its initial value gives a positive lower bound for $\ddot a/a$ in all four controls. For every constant $\Gamma>0$, complete vacuum decay eventually lets positive spatial curvature halt expansion in this model, regardless of how much expansion preceded it. The quantitative size at turnaround is sensitive to the rate and to continuing the specified exterior, dilution and transfer laws. [Proof for all positive rates](turnaround.md)

## Reproducing and checking the calculation

From this directory run `python -IB check.py --output /tmp/hdblast-dynamics.json` with NumPy and SciPy. The full study runner also verifies the SHA-256 digests of the inherited inputs. [Calculation](check.py) · [Study replay](../study.py)

The early solver uses DOP853 and $s=\Gamma(t-t_0)$ as the clock. It evaluates the exponential vacuum exactly and independently integrates the expansion work $\int 3H(e+p)\,dt$. The largest absolute error in $e+\int3H(e+p)dt=e_0$ is $3.4\times10^{-16}$ or less across these runs. An independent RK45 solver uses $N$ as its clock and evolves $T=V+r$ and $f=r/T$ via $d\log T/dN=-4f$ and $df/dN=(1-f)(\Gamma/H-4f)$. At the four recorded early events the clocks agree within $4.7\times10^{-12}$ in relative elapsed time and in absolute $r/e$ and $p/e$. Solving the one-e-fold deadlines in this second system and evaluating the events again in proper time gives $|N-1|<3\times10^{-11}$ for both thresholds on all four endpoint states. Rate offsets of $10^{-5}$ on either side bracket the threshold.

Late in the expansion, the solver evolves the positive quantity $C=(V+r+S)a^4$, including its remaining source $\dot C=4HVa^4$. At $s=28$ every run satisfies $r+S>V$ and $4H<\Gamma$. Thereafter $\ddot a<0$ while expanding because $3(e+p)\ge2e$, and $H$ decreases. The ratio $V/(r+S)$ continues to decrease. If $C_t,H_t,V_t,a_t$ denote the quantities at this time, $a\le a_t\exp[H_t(t-t_t)]$ gives

$$
 C_t\le C\le C_t+\frac{4H_t}{\Gamma-4H_t}V_t a_t^4.
$$

Inserting the two bounding coefficients into $\dot a^2=a^2e(2+e)+\mu/a^2-1$, with $e=C/a^4+D+K$, brackets the root in radius since each positive-density term in $\dot a^2+1$ decreases with $a$ for fixed $C$. The calculation retains the source in the enclosed trajectory. It switches from log radius back to scaled proper time before the turn and uses the regular acceleration equation there. The largest absolute residual in the squared-speed constraint during the final integration is below $1.9\times10^{-12}$. Refining the integration changes the selected physical event and turnaround outputs by less than $5.7\times10^{-11}$ relative. These tolerances concern numerical accuracy within the stipulated effective equations.
