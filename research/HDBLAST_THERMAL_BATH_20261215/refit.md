# How much does a different temperature change the amplitude fit?

The [earlier power calculation](../HDBLAST_SCALAR_POWER_20261214/method.md) treated the post-bounce radiation like a gas with 106.75 relativistic degrees of freedom. A much larger thermal sector is colder at fixed density. This changes the power from a classical random force. Can recalibrating the length still put most of the incident pulse below the trial five-dimensional cutoff?

## A comparison with prescribed drag

Keep the old constant drag and scalar response, the minimal initial state and the old transfer equations. Use the four original input 0 histories at match 7 with mass .02, plus both inputs for each of the three [joint changes to the pulse and response](../HDBLAST_SCALAR_POWER_20261214/joint.md). Redirect heating at the latest time giving the illustrative $\Delta N_{\rm eff}=.2$ as in the [exit test](exit.md). Only the visible fraction $v=1-\beta\simeq .934596$ enters the new scale mapping. For a fixed length the present radius and pivot harmonic scale by $v^{1/4}$ and the absolute curvature parameter scales by $v^{-1/2}$.

At each proposed length, locate the revised crossing. Maximize $X=T/H_{\rm phys}$ there using the [independent-sector scale cuts](hierarchy.md). For each such choice freeze the fitted charge parameter $t$ and normalization $C$ when converting the old temperature history over the mode integration interval and the nearby wavenumbers. At fixed radiation density this gives

$$
 \theta=\frac{T}{T_{\rm old}}=
 \left[\frac{106.75}{45\pi^2}\frac{(1-t)^4}{C(1+2t)}\right]^{1/4},
 \qquad \mathcal P_{\rm comp}=\mathcal P_{\rm init}+\theta\,\mathcal P_{\rm driven,old}.
$$

The second relation follows because the white force covariance is linear in temperature at fixed drag. This prescription fixes a temperature ratio. It leaves the response unchanged and omits chemical perturbations, changes in the noise law, and perturbations of the exit. The earlier propagation is used only as a sensitivity test. The [evolving charged model](evolve.md) needs its own perturbation theory.

## Numerical test

[The solver](refit.py) varies $\ln L$ over lengths from $10^{-32}$ to $10^{-29}$ metres, targeting $2.1\times10^{-9}$ at $0.05$ per Mpc. It starts each mode at physical momentum $p_i=5H_{{\rm phys},i}$ (x5) or $p_iL=1$ (unit). At the fitted length it compares both power terms in spatially flat and Newtonian gauges to relative tolerance $2\times10^{-8}$. It also compares central differences for the tilt with log steps .05 and .025 to absolute tolerance $10^{-5}$.

The [20 fits](refit.csv) have $1.159\lesssim X\lesssim 5.909$. None reaches the trial $X=10$ after recalibration. Only input 1 stretched by eight with initial drag .30 reaches 90% of incident energy below $M_5$ under either start rule, and then only with the unit start.

| Start for that input | $L$ in metres | Energy below cutoff | $p_i/T_i$ | Scalar tilt | Vacuum tensor ratio |
|---|---:|---:|---:|---:|---:|
| x5 | $7.360\times10^{-31}$ | 89.66% | .879 | .98009 | .00403 |
| unit | $7.610\times10^{-31}$ | 90.14% | 2.878 | .98227 | .00377 |

This small change across the threshold depends on the initial prescription. The ratio $p_i/T_i$ spans roughly .879 to 7.21 over the table, often outside a low-frequency classical approximation. In the unit example even the leading relation required to sustain fixed drag [fails](persistence.md) with 24.86 e-folds of acceleration remaining and $\epsilon=.03557$. A fitted amplitude alone gives little guidance on whether this bath can realize the prior model.

In the table, **band** integrates the full prescribed incident pulse spectrum below the trial cutoff. **L90** gives the length required for 90% and **at90** gives the power divided by the target at that length, with crossing and temperature recalculated. **vac_frac** gives the initial contribution divided by total comparison power. **supply** is $gu^2/(Hw)$ at crossing. **G_crossed** flags a loss of the allowed charge solution, with **G_remaining** and **G_eps** evaluated there or at the end if there is no crossing.
