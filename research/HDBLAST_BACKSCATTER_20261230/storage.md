# How much energy must remain after expansion?

[Study](README.md) · [Calculations](storage.py) · [All nine histories](storage.csv) · [Four fitted measurements](counterexample.md)

A shell can take in energy and spend some of it doing work as it expands. The earlier the energy arrives, the more expansion is available to reduce what remains. This gives a test even if none of the returning rays can be tracked.

## Endpoints alone

Use the three-dimensional spherical receiver in the five-dimensional model. All amounts are per unit solid angle. Subtract the constant tension from the density and its negative pressure from the pressure. Let $U=R^3\rho$ denote stored energy, $p$ the surface pressure above tension, and $dQ=2R^3 j\,d\tau$ signed energy received across both faces. Here $Q$ denotes energy only. The passive charge in the particle code is separate. Assume the only terms in the balance are

$$
 dU=dQ-3pR^2\,dR .
$$

Start empty, with $R$ increasing from $R_0$ to $R_f$. If $p\le w\rho$ for a constant $w\ge0$, then $d(R^{3w}U)\ge R^{3w}dQ$. Define $a=(R_0/R_f)^{3w}$, $Q=\int dQ$ and $N=\int[-dQ]_+$, the accumulated magnitude of periods of net loss. The sharp balance bound is

$$
 U_f\ \ge\ \int(R/R_f)^{3w}dQ\ \ge\ a(Q+N)-N.
$$

The second inequality follows by using the smallest weight for gains and the largest for losses. With $p=w\rho$, impulses of gain at the beginning and loss at the end attain the bound whenever the resulting energy is nonnegative. This sharpness statement concerns energy balance alone. Finite powers and gravity impose additional restrictions.

For $N=0$ and $0<U_f<Q$ the pressure ceiling must satisfy

$$
 w\ge\frac{\log(Q/U_f)}{3\log(R_f/R_0)} .
$$

Radiation in the shell has $w=1/3$. At that ceiling and $R_0=2$, the three finest wave targets give

| Drive | Net input $Q$ | Actual $U_f$ | Minimum at $N=0$ | Required $w$ at $N=0$ | Required $N$ at $w=1/3$ |
|---|---:|---:|---:|---:|---:|
| Disabled | 0.032650 | 0.010354 | 0.012399 | 0.39537 | 0.003296 |
| Centered | 0.032906 | 0.010303 | 0.012498 | 0.39984 | 0.003540 |
| Offset | 0.033828 | 0.009709 | 0.012862 | 0.43027 | 0.005087 |

The last column is $\max(0,(aQ-U_f)/(1-a))$. With nonnegative inflow, radiation fails for **any return law** that preserves these assumptions. The excess over the simulated target is 19.74% to 32.55% across three drives and three resolutions. If the four measured values $R_0,Q,R_f,U_f$ can each shift by at most $\epsilon$ times its value, the most favorable radiation ratio $r=R_0 Q/(R_f U_f)$ becomes $r[(1-\epsilon)/(1+\epsilon)]^2$. All nine failures persist for 4.5% errors in those four quantities. Different errors on densities, integrated quantities or clocks require propagation separately.

## What if the receiver also emits?

The scalar simulations actually **do** include periods of negative net flux. Their total $N$ exceeds the last-column requirement. The timing of these losses decides the stronger test. Holding the measured $R(\tau)$ and $j(\tau)$ fixed, evaluate $B(w)=\int (R/R_f)^{3w}dQ$.

| Fine drive | Actual $N$ | $B(1/3)$ | Ceiling required by the recorded path |
|---|---:|---:|---:|
| Disabled | 0.008282 | 0.015853 | 0.54300 |
| Centered | 0.008112 | 0.015857 | 0.54273 |
| Offset | 0.008055 | 0.015422 | 0.53562 |

Even with those losses, $B(1/3)>U_f$. The last column solves $B(w_*)=U_f$. Signed flux can defeat a naive monotonicity argument. For these quadratures the running sum of the increments weighted at $w_*$ stays nonnegative at every node. For any smaller $w$, the multiplier $(R/R_f)^{3(w-w_*)}$ decreases toward one. Summation by parts gives $B(w)\ge B(w_*)$, strictly here because some positive partial sums precede further expansion. This verifies the lower threshold on the sampled histories. Matching every intermediate $U$ or solving for the motion can impose stronger conditions. The fitted particle model changes both the flux history and the receiver material.

The [calculation](storage.py) uses trapezoidal weights in proper time, checks positive expansion and partial sums, and verifies the [full results](storage.csv) against [517 nodes per run](targets.csv). The coarser quadrature changes the inferred path ceiling by less than 0.0001. These are simulated histories with finite discretization. A contracting phase, extra energy reservoir, different initial contents or a different work law requires a new bound.
