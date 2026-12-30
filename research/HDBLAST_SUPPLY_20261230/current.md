# Where the reflected energy and internal charge go

[Study](README.md) · [Two intervals per run](current.csv) · [Check](current.py) · [Junction and charge equations](charge.md)

**During release, more scalar energy returns to the two gaps than reaches the wall.** This holds for the six pilot and mesh runs of the continuously loaded model. The comparison uses proper energy per unit solid angle at the receiver. The first interval runs from radius two until the clock reaches 0.640. The second runs until the release coupling first reaches zero.

| Mesh run | Net energy into wall before release | Net energy into wall during release | Charge at start of release | Charge at end |
|---|---:|---:|---:|---:|
| Disabled | 0.034358 | −0.004525 | 16.892 | 8.047 |
| Centered | 0.034608 | −0.004407 | 16.662 | 8.102 |
| Offset | 0.035767 | −0.003592 | 15.887 | 8.156 |

This compares intervals of different lengths. It does not establish that release causes the reversal. Once loading and the direct drive cease, the pump, field and reservoir enter the junction through their conserved combined conformal energy and corresponding radiation pressure. Changing how this energy is divided leaves the classical evolution unchanged in that regime. The charge is the internal rotation of the classical trace. Its reduction agrees with the torque from the bulk. These waves can encounter the emitter or wall again. The calculation cannot identify a permanent escape fraction.

## Reading the balances

Use the [same three integral identities](charge.md) with the appropriate limits for each interval. **Incoming**, **returned**, **expansion**, **mass_flux**, **mass_normal** and **charge_flux** are integrals over that row alone. The other columns give endpoint values. The first row starts with zero matter energy, mass parameter eight and zero trace charge. For the second row, take the starting values from the first row.

For example, during the centered mesh release the wall receives 0.0395794 and returns 0.0439866. Expansion contributes −0.0033168. Together these lower the proper energy from 0.0165760 to 0.0088520. In the one-gap mass equation the flux contributes +0.04447 and the normal stress contributes −0.34069. Omitting normal stress would change the predicted sign of the mass change. The **j** column is instantaneous. In the offset run it ends positive despite the negative integral.

The check also subtracts the combined conformal energy of the pump, field and reservoir from the total above tension. The remaining trace energy must exceed or equal $|L|\sqrt{64R^2+35}$ for internal charge $L$. This follows by applying Cauchy–Schwarz to the charge and the arithmetic–geometric mean inequality to the kinetic and potential energies with the lowest angular eigenvalue 35.

Across all 12 intervals the maximum absolute residuals in proper energy, one-gap mass and charge are below $1.62\times10^{-7}$, $2.42\times10^{-4}$ and $1.11\times10^{-4}$. For the finer bulk mesh alone these fall below $7.34\times10^{-9}$, $3.09\times10^{-5}$ and $5.0\times10^{-6}$. They check the finite calculation. They give no bound on the error of the continuum solution.

Run **python3 -IB current.py** to check the table. After generating the pilot and mesh [launch](collect_wave.py) and [release](discharge.py) files, run **python3 -IB current.py CACHE** to reconstruct both intervals by cubic spline quadrature in radius. Append **--write** to regenerate the CSV.
