# Independent receiver integration

The field turned back below the barrier in both primary launches, well after the wave crossed the energy benchmark. A second calculation resolved the same two events to within $1.65\times10^{-12}$ in dimensionless receiver time. Both calculations used the same incident pulse.

## What changed

[recheck.py](recheck.py) uses the recorded signed incident amplitude $j(t)$ from the 16,384-step runs, interpolated by a cubic spline in receiver proper time. It reads the original sampling times, including the final grid sample just beyond reversal. It uses the initial radius, expansion rate and gap mass from the record. It obtains the benchmark independently from the archived cold cut. Neither the field nor wave histories are inputs to this integration. The recorded event summaries supply comparison values.

For the two independent quadratures of $n=3$ at $K=1000$, let $X=nq$ and $Y=q'$ in the normalized wave coordinates. The prime denotes a conformal derivative. With $s=a_0^2 10^{-30}$, take $X_0=(s,0)$ and $Y_0=(0,s)$. Evolve $X/s$ and $Y/(s\sqrt{B/n})$ for numerical scaling. Replace the velocity equation by a shifted momentum equation,

$$
P = a^3 u + \frac{B}{2n}(|X|^2-|X_0|^2),\qquad
\dot P = a^3 [b(2j-bu)-V_{,\phi}].
$$

Since $\dot X=nY/a$, differentiating the second term in $P$ cancels the wave force in $d(a^3u)/dt$. This gives an independent way to recover $u$ algebraically at each stage. The solver evolves the wall mass by its signed flux law and checks the junction equation. It integrates total material work and conformal wave work separately. All receiver equations are implemented in this script without importing the coupled solver.

## What agreed

| Mixture | Benchmark time | Reversal time | Field at reversal | Wave density at reversal |
|---|---:|---:|---:|---:|
| 0 | 0.002572086086 | 0.002864475523 | 0.000372322053 | 0.01005216692 |
| 1 | 0.002555860425 | 0.002849589987 | 0.000371016195 | 0.01005158268 |

The table shows DOP853 values. Relative tolerance was $5\times10^{-13}$ and the maximum time step was $10^{-6}$. Using relative tolerance $10^{-11}$ and a fourfold larger maximum step changed the event times by less than $2.1\times10^{-13}$.

The largest absolute differences from the coupled solver were below $1.65\times10^{-12}$ for the first benchmark time and $7.88\times10^{-13}$ for reversal. The field, wave density and expansion rate at reversal differed by less than $1.77\times10^{-13}$, $2.20\times10^{-10}$ and $1.94\times10^{-11}$ respectively. Over accepted steps in the tighter integrations the largest absolute residuals were below $4.54\times10^{-13}$ in the junction expressed in mass units, $2.76\times10^{-14}$ in the comoving material energy and $3.56\times10^{-15}$ in the conformal wave energy.

These differences describe this numerical comparison. Errors in the incident history, the gravity model or the treatment of spatial stress are shared. Replaying the receiver cannot independently check the emitter or propagation through the gap.

Run `OPENBLAS_NUM_THREADS=1 python -I -B recheck.py` from this directory. The script reports both integrations' differences and fails if event ordering changes or comparisons exceed its numerical tolerances.
