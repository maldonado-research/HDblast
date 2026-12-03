# Energy on the first scalar ascent

The initial wall response can be localized. The potential rises from zero at $\phi=0.004$ to $0.111$ at $\phi=0.012$. Across that interval the gauge coupling is already on its plateau, neutral driving begins later at $\phi=0.03$, the initial matter sector is empty and the explicit friction coefficient is zero. Substituting these coefficients into the wall scalar equation gives

$$
 \frac{d}{dt}\left(\tfrac12\dot\phi^2+V\right)=-3H\dot\phi^2,\qquad H=\dot a/a .
$$

A contracting shell can give kinetic energy to the scalar. On the first ascent, expansion work below means the *signed* quantity $W=-3\int\dot\phi^2\,d\log a$. It is positive for the cases shown. The available energy on this ascent is the kinetic energy at first entry plus $W$ through the first turn or first exit over the top. Comparing that quantity with $0.111$ measures the shortfall or surplus on the actual trajectory. It does not prescribe the minimum source energy required under different dynamics. [Inherited scalar forces](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp)

| Source and radial refinement | Entry kinetic energy | Work during ascent | Surplus above step height | First ascent |
|---|---:|---:|---:|---|
| Prescribed pulse, native | 0.116711 | +0.001043 | +0.006754 | Crosses |
| One mode, $\omega d=1$, native | 0.060451 | +0.000927 | −0.049623 | Turns |
| One mode with return routed to a load, native | 0.060384 | +0.000632 | −0.049984 | Turns |
| Two modes with a shared current, eightfold | 0.113506 | +0.001061 | +0.003566 | Crosses |

The code locates the first upward entry by linear interpolation, then stops at the earlier of an upward top crossing and a change in velocity from positive to zero. The trapezoidal integral in $\log a$ uses the full saved sampling between those interpolated endpoints. The closing error compares that integral with the independently reconstructed change in kinetic plus potential energy. The empty control stays below the step. The JSON records the result for every live run and the sampled nominal curves used for the figure. [Calculation](check.py) · [Budgets and plotted samples](results.json)
