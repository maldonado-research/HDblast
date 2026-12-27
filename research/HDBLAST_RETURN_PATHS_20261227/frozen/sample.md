# A check of six carriers during launch

[Changing launch](../launch.md) · [Python calculation](sample.py) · [Stationary bounds](README.md)

At source age 0.10001 the six sampled carriers use **88.7% to 90.4%** of the conservative thermal power allocated to each. This check follows one fixed direction from an empty start. The one-direction sample cannot establish the bounds for the whole launch.

Take the direction at the median of the outgoing power at the final age, $q=3.21232579247\times10^{-5}$. Keep it fixed as the beam expands. Use the detuned center 1000, delay $2\times10^{-10}$ and amplitude retention 0.9999 from the [time-dependent construction](../launch.md). The two lifetimes are 0.00016 and 0.00032. Use its notation $h$ for resonator state, $p$ for fresh input, $N=K\alpha_n$ and $P_n$ for the available power at the conservative temperature. Each row includes the full spherical multiplicity.

| Branch | Harmonic index $n$ | Angular frequency | State modulus divided by $N$ | Fresh power divided by $N^2$ | Fresh power divided by $P_n$ |
|---|---:|---:|---:|---:|---:|
| Fast | 38910 | 680010.36 | 0.021620 | 0.893225 | 0.891747 |
| Fast | 165479 | 2891992.67 | 0.005079 | 0.888522 | 0.887052 |
| Fast | 1286299 | 22479996.12 | 0.000653 | 0.904832 | 0.903335 |
| Slow | 41199 | 720014.06 | 0.010211 | 0.889427 | 0.887921 |
| Slow | 163419 | 2855991.09 | 0.002572 | 0.888584 | 0.887079 |
| Slow | 1290876 | 22559986.03 | 0.000325 | 0.905234 | 0.903700 |

Run **python3 -IB sample.py** with NumPy. The calculation uses 624,838 fast and 627,129 slow frequencies for the thermal normalization. In each sorted list of length $m$ it evolves entries 0, $\lfloor m/10\rfloor$ and $m-1$. It interpolates the normalization by a degree-16 Chebyshev polynomial on temperatures 1,200,000 through 1,420,000. At 12 test temperatures including the final one, relative differences from direct thermal sums were below $2\times10^{-12}$. The [power convention](../../HDBLAST_RESONATOR_BUDGET_20261227/split/split.md) uses $I_4=24\zeta(5)$. Summing through 100,000 omits less than $10^{-18}$ in $I_4$ by the integral test.

For $a=2.5/T+i(\omega-1000)$, time step $l$, $R=e^{-al}$ and $L=(1-R)/(al)$, propagate a piecewise linear prescribed envelope by the exact step

$$
 h_{j+1}=Rh_j+\frac{2.5}{Ta}\left[(L-R)y_j+(1-L)y_{j+1}\right].
$$

The calculation sums these contributions directly to one delay before the endpoint, then takes the last step. It reconstructs both physical ports before rotation, solves the mixer equation for the fresh field and compares with the explicit inverse. It also checks the energy rates of the state and flight against fresh power minus output, unused power and attenuation. The largest absolute energy-rate residual divided by the carrier's output power was below $10^{-13}$.

The ramp uses 2048 steps and then doubles three times. The short interval after the ramp up to one delay before the endpoint uses 2, 4, 8 and 16 steps respectively. The last delay is always one step. The final refinement changed the three displayed ratios by less than $10^{-8}$ in absolute value. These are numerical consistency checks. They assume the prescribed time correlations and do not test how to prepare them.
