# Does gradual turn-on change the result?

[Study](README.md) · [Eulerian equations](retarded.md) · [Smooth source](launch.md) · [Numerical check](ramp_check.py)

Replace the sharp start with a gradual increase in power during the first 0.1 units of emitter proper time. Compare each trial with an unsteered finite band **having the same power ramp**. The late gain still crosses 5.6824% in this numerical test. It takes a larger steering amplitude than the sharp-start trial.

| Inner edge parameter $\delta$ | Previous mean | Late mean | Closing density | Cumulative heat | Expansion work |
|---:|---:|---:|---:|---:|---:|
| 0.0036 | −3.3894% | +5.1024% | +0.0314% | −0.0700% | −0.0949% |
| 0.0040 | −3.8345% | +5.7295% | +0.0356% | −0.0795% | −0.1078% |
| 0.0050 | −4.9538% | +7.2757% | +0.0464% | −0.1038% | −0.1408% |

The unsteered late mean is about $8.6899022\times10^{-7}$ and the closing density is about $3.0354165\times10^{-6}$. Changing the turn-on changes the control itself. At $\delta=0.0036$ the earlier sharp-start calculation exceeded the target relative to its own unsteered finite band. Here it falls short. The exposure times remain tied to the same radial vacuum marker.

## Transport at vanishing initial current

With source time $s$ put
$$
 \nu(s)=\begin{cases}
 0 & s\le0,\\
 (s-0.1\sin(10\pi s)/\pi)/2 & 0<s<0.1,\\
 s-0.05 & s\ge0.1 .
 \end{cases}
$$
Evaluate the original uninterrupted $\Sigma,b,\mu_e$ and $J_0$ at $\nu$. The actual emitted current is $\nu' J_0$. Use scale 800 and the same width formula with $J_0$ evaluated at $\nu$, retaining the original steering gate $h(s)$. The reduced current occupies a smaller fraction of the available ports.

The physical source mass ceases to be a regular coordinate at $s=0$ since $d\mu_e/ds=0$ there. The optional **ramp** argument to [retarded.cpp](retarded.cpp) therefore switches the advected label to $8-s_i$. At $x=0$ the program computes $s_i(u)$ from $ds/du=b(\nu)$ by fourth-order Runge–Kutta with steps no larger than $1/4000$. The retarded field equations and absorber then use
$$
 \partial_u m_i=4 e^3 b(\nu_i)\nu'(s_i)J_0(\nu_i)\,\partial_u(8-s_i)
$$
for the physical mass derivative. In vacuum the derivative vanishes. No initial step in the current is required.

Run **python3 -IB ramp_check.py**. Refining the retarded grid count, quadrature order and radial resolution from $(900,4,240)$ to $(1800,8,480)$ changed each of the five observables by less than $4.3\times10^{-6}$ fractionally in all four trials. At the finer resolution the sampled mass, $W$ and heat residuals remained below $5.2\times10^{-6}$, $3\times10^{-10}$ and $1.2\times10^{-7}$. The table is numerical evidence for a specific prescribed launch. Other launch durations, emission mechanisms and absorption laws can change the response.
