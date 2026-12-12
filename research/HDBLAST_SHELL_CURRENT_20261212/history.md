# Comparing the long-wave bounds with the original trajectories

Using [the prior passive law](https://doi.org/10.5281/zenodo.25134675), we repeat two launch shapes and two conductivities at both grid sizes. This is an application of [the impulse bounds](impulse.md) to a model with positive products. It uses no quantum current. We chose a comparison that reaches the common target and another that falls short, having seen the earlier results.

The stopping point here is the first detected crossing of **total** wave plus reservoir density $7.5\times10^{-8}$, or the last launch knot when that crossing is absent. We locate a crossing inside the sampled bracket with the earlier cubic Hermite procedure. The old conditions for a useful hot phase were more demanding.

| $\nu$ | Pulse | Stopping time | Total density | Maximum signed integral $M$ | Peak RMS field divided by $E_0$ |
|---:|---:|---:|---:|---:|---:|
| 290000 | 0 | 0.0105860 | $7.50\times10^{-8}$ | $1.5152\times10^{-7}$ | 156,887,000 |
| 290000 | 1 | 0.0106181 | $7.50\times10^{-8}$ | $1.5262\times10^{-7}$ | 155,651,000 |
| 320000 | 0 | 0.0108334 | $4.50\times10^{-11}$ | $3.7817\times10^{-9}$ | 3,422,700 |
| 320000 | 1 | 0.0109366 | $5.67\times10^{-11}$ | $4.3022\times10^{-9}$ | 3,785,500 |

Values use the 16,384-step runs. All four have one helicity and $n=3$. The sampled $|A_f|+\operatorname{TV}(A)$ estimates are about 1.474 and 1.465 for pulses 0 and 1. The strong damping cases fall short even of the necessary $M>7.87435\times10^{-8}$. Their peaks clear the weaker field floor of 3.3832 million but miss the stronger floor of 4.106 million. All maxima and variations here are estimates at knots. Sub-step excursions are possible. The table does not certify any continuous upper bound. In particular, the local [precursor enclosure](precursor.md) addresses a different, much shorter interval.

For an independent accounting check, form $I=(X-X_i)/3$ and $D=X_i\cdot I+3|I|^2/2$. Reconstruct scalar work as $B[A_f D_f-\int D\,dA]$ using a trapezoidal rule and compare with the integrated work variable. At the fine resolution the largest relative difference is below $1.17\times10^{-7}$. Direct quadrature of $Y$ in conformal time differs from the endpoint $I$ by less than $6.0\times10^{-7}$ of $M$. Both errors shrink by about four on doubling the resolution. See [all eight rows](history.json) and [the calculation](history.py).
