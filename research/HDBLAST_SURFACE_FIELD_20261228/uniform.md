# Independent uniform-radius calculation

[Implementation](uniform.py) · [Previous radial scheme](../HDBLAST_RECEIVER_DELAY_20261228/uniform_delay.md) · [Emitter equations](../HDBLAST_ANGULAR_RESPONSE_20261228/model.md)

This scheme evolves $Y=(r/e)^{3/2}\Phi$ through $\partial_rY$ on the moving grid $r=s+(R-s)x$. The fields have two scalar copies at degree seven followed by two at the chosen partner degree. The source evolves total surface energy, phase charge and angular momentum. Its clock speed follows from the positive energy root. Only the two displacement columns of the material table use zero initial slope. The right endpoint retains the original not-a-knot condition.

## Momentum and boundary closure

Let $t$ be receiving proper time and $C=dt/du$ for source age $u$. For each degree with $\lambda=\ell(\ell+2)$, the solver evolves the surface momentum per face $M=ZR^3\dot\Phi$ according to
$$
 \frac{dM}{du}=-CR^3\left[n\Phi+Z(\mu^2+\lambda/R^2)\Phi\right].
$$
The restoring force, surface stress and copy charge use the trace reconstructed by **radial integration**. The solver separately integrates $d\Phi/du=CM/(ZR^3)$ as a consistency check. The outer derivative is iterated with the field and metric constraints. For incoming characteristic $S=(U-n)\Phi$, expansion rate $k$ and total surface density $\sigma$ the endpoint satisfies
$$
 \Phi_r=\frac{2M/(ZR^3)-S}{R(\sigma+k)} .
$$
At every RK4 stage the scaled correction to $\partial_rY$ must fall below $2\times10^{-12}$. The code recomputes $U\Phi$ and $n\Phi$ using the converged radial derivative and time derivative of the actual field.

Radiation is absent in this boundary action. The incident and returned energies include both faces. Their difference minus work $\int 3pR^2dR$ must equal $R^3\rho$, where $\rho,p$ exclude tension. The rotation charge on one face, $\sum_j(\Phi_{j,1}M_{j,2}-\Phi_{j,2}M_{j,1})$, enters the full charge balance directly. Its independent check integrates the current from the field. An additional bilinear check uses the earlier mixed-degree identity with the actual normal derivative. This method integrates the moving-endpoint mass equation independently of the radial constraint, and the temporal junction independently of the expanding root.

## Repetition

With Python 3.12, NumPy and SciPy, run the following for the two 160-cell preparations with mass 8.

    OPENBLAS_NUM_THREADS=1 python3 -IB uniform.py

The program uses a Courant factor of 0.54, an upper step bound of 0.00025 source age, and a bound of 0.000025 after source age 0.21 in the larger-seed A runs. Another bound resolves the faster wall scale $\max(Z^{-1},\sqrt{\mu^2+63/R^2})$ with at least ten steps per inverse rate in proper time.

Call the following with $(\text{spring},\text{seed})=(0,3.16\times10^{-9})$ or $(200,10^{-12})$ for A or B. The positive integer refinement factor divides the time step bounds. The returned array has one row per accepted state, including the initial state. Energies and integrated charges are per unit solid angle.

    run(cells,spring,seed,Z=.05,mu=8.,end=.42,degree=5,refine=1,high=False)

The default uses a third-order interior derivative and a second-order final interior stencil. Setting **high=True** uses six-point fifth-order derivatives through the interior with fourth-order five-point closures at the last two interior points near the receiver. Both choices retain the same corrected trapezoid quadrature, temporal method and endpoint iteration. The formal stencil orders do not guarantee matching global convergence in the presence of reflected fronts.

| Zero-based columns | Quantities in order |
|---|---|
| 0–5 | Source age, internal angle, angular velocity, source radius, receiver radius, excess density |
| 6–9 | Bilinear defect, bulk part of that identity, angular momentum, outer mass defect |
| 10–14 | Potential, clock speed, peak radial partner norm, dimensionless displacement, receiver age |
| 15–19 | Receiver conformal time, excess pressure, incident energy, returned energy, work |
| 20–26 | Energy defect, total charge defect, one-face surface charge, expansion defect, expansion rate, surface charge defect, largest absolute trace defect across components |
| 27–30 | Wall field in degree and copy order |
| 31–34 | Wall velocity in the same order, differentiated in receiver age |
| 35–37 | One-face flux into the wall, normal pressure and outer mass |

Both methods use the same source table and equations. Agreement tests their implementation and resolution. The checks cannot independently justify the action as a model of ordinary matter.
