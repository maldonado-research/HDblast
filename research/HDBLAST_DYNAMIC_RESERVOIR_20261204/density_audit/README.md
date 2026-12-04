# Independent gravity evolution and the stress of the density switch

A shell with a density-controlled interaction can conserve energy only if the force and pressure of that switch are included together. This calculation evolves the late receiver using the amount of expansion $N=\log(a/a_{120})$ as the independent variable. It tests the proper-time calculation with two fine-grid emitter preparations, all eight launch phases in $\pi/4$ increments, and controls that switch off either coupling on the center preparation. Each source phase is transported from radius 2 by the corresponding independently regenerated transfer matrix. A second audit uses the full fixed-budget launch reruns. Where the native shell reaches the matching radius with its gate closed, it supplies a fresh endpoint state and transfer matrix for all eight phases.

The same four of sixteen active fine-grid combinations passed both event thresholds with either launch-energy accounting. The other twelve remained below the saddle through proper time 12 in each scan. The fixed-budget replay subtracted the slow oscillator energy from the launch pulse. Both recalculated shells reached the matching radius with the interaction still closed. These are deterministic tests at selected phases. A phase probability would require a launch-phase distribution.

| Emitter preparation | Launch phase | Nominal saddle time | Fixed-budget saddle time | Nominal first majority (time, radius) | Fixed-budget first majority (time, radius) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Center | $\pi/4$ | 0.52126 | 0.52233 | 1.86947, 294.99 | 1.87726, 296.10 |
| Center | $\pi/2$ | 0.85890 | 0.84908 | 2.69645, 439.54 | 2.65546, 430.91 |
| Half-positive | $3\pi/2$ | 0.47064 | 0.47182 | 1.73309, 276.42 | 1.72468, 275.30 |
| Half-positive | $7\pi/4$ | 0.67962 | 0.69146 | 2.05557, 322.57 | 2.08285, 326.84 |

The two solvers agree on all event classifications in the 32 active runs and both nominal link-removal controls. The largest relative difference in matched radii or times was $2.52\times10^{-10}$ on the nominal budget and $2.02\times10^{-10}$ on the fixed budget. At center phase $\pi/4$, the first majority time agrees within $8.16\times10^{-11}$ relative.

## Evolving gravity with pressure

Use the dimensionless shell energy density $e$, pressure $p$, incoming and outgoing electric fields $I,O$, $J=I^2-O^2$, normal pressure $P_n=I^2+O^2-B^2/2$, and bulk mass density $u=\mu/a^4$. The Raychaudhuri equation on the expanding branch is

$$
\dot H=a^{-2}-3(1+e)(e+p)-2u-2P_n .
$$

The proper-time calculation sets $H$ from the Friedmann constraint. Here $G=H^2+a^{-2}-V_0(2+V_0)$ is a dynamical variable, with $G_N=-6(1+e)(e+p)-4u-4P_n$. The mass evolves separately as $M=e^{4N}u$, $M_N=-4e^{4N}[P_n+(1+e)J/H]$. Recover $H$ only from $G$, and track the baseline-subtracted constraint

$$
C=G-(e-V_0)(2+e+V_0)-u.
$$

The code evaluates $e-V_0$ directly from the tilted-quartic polynomial difference and the other energy components. This avoids subtracting the plateau to infer a much smaller bulk mass. The scalar field, canonical scalar momentum, comoving radiation, magnetic flux, electric displacement and oscillator quadratures all evolve in $N$. LSODA integrates to the first radiation majority, first zero of the bulk mass, or elapsed proper time 12, whichever comes first. The audit compares the first saddle and first majority with proper-time DOP853 outputs, including absence of events. Later oscillations and late thermalization lie outside these event comparisons.

## Why changing the switch contributes to pressure

Take a conserved neutral rest density $d$ with $d_N=-3d$. The parity-odd coefficient is $h(q,d)=2\lambda qg(d)$. At fixed conserved number current density the metric variation is $\delta d=(d/2)(g_{\mu\nu}+u_\mu u_\nu)\delta g^{\mu\nu}$, where $u^\mu$ is the neutral four-velocity. The electromagnetic four-form itself is metric independent. The local action convention $+hXB$ then gives an isotropic interaction pressure

$$
p_c=-d h_d XB=\frac{2\lambda}{3}qg_NXB.
$$

Indeed, the displacement equation contains the reciprocal term $-B\dot h$. Its energy transfer cancels the axial scalar power $2\lambda g\dot q XB$ and the pressure work $3Hp_c$. For the passive oscillator port the source power sent to the receiver and the other output is $4a^3 I X$, which equals $2a^3[J+X^2]$. The port is modeled as a reciprocal boundary relation. A microscopic mechanism for the variable port would require additional dynamics.

To isolate the effect, the omission control removes only $p_c$ from gravitational acceleration, starting from the same center phase-zero conditions. Keep both reciprocal forces and integrate through the switch. The exact derivative of the now-violated constraint is

$$
C_N=6(1+e)p_c .
$$

The control measures its actual constraint departure against this independently accumulated integral. The absolute defect depends on the units and parameters. For the center emitter at phase zero the predicted defect is $9.3622\times10^{-13}$ at full opening. The correctly coupled constraint stays within $1.5\times10^{-22}$ over the same switch.

## Does the small homogeneous pressure ensure local stability?

Consider one local cold-fluid completion with rest energy $d$, keeping the scalar and the applied electromagnetic fields fixed while compressing the neutral material. Write $h_N$ and $h_{NN}$ for derivatives along $d=d_0e^{-3N}$ at fixed $q$. The local test-fluid action is $-d+h(d)XB$. Its compressional curvature divided by enthalpy, at fixed physical $X,B$, is

$$
K_{X,B}=\frac{-d^2 h_{dd}XB}{d(1-h_d XB)}
=-\frac{(h_{NN}/9+h_N/3)XB}{d+p_c}.
$$

At fixed magnetic field and *canonical electric displacement* $D_{\rm can}=kX+hB$, the local energy contains $(D_{\rm can}-hB)^2/(2k)$. Differentiating the energy twice instead gives

$$
K_{D,B}=K_{X,B}+\frac{(h_N/3)^2B^2}{k(d+p_c)} .
$$

The outputs tabulate the minimum and maximum of each quantity and the corresponding proper times on a 321-point log-radius mesh from the match to full opening, using the active part of the ramp. The code verifies $d+p_c>0$ for those evaluations. Inside the smooth layer it also checks both curvatures by varying the density by a relative $10^{-4}$ in each direction and differencing the local energies. Both derivatives are dimensionless. Every active combination under both launch-energy accountings exhibited an interval of negative curvature under both prescriptions. For the center preparation at phase zero the fixed-displacement curvature reached about $-0.000506$ near proper time 0.0772 and $+0.296$ near time 0.1434, while the peak absolute switch pressure was 0.5942% of the neutral rest density. The nominal minimum was at center phase $3\pi/2$, proper time 0.15288, giving $K_{X,B}=-0.00110443$ and $K_{D,B}=-0.00110396$. The fixed-budget minimum was at center phase $\pi/2$, proper time 0.15423, giving $K_{X,B}=-0.00143041$ and $K_{D,B}=-0.00142976$. The independent energy differences reproduced the sampled analytic curvatures within $10^{-6}$ in absolute units. A negative value identifies negative local curvature for the stated held variables. Characteristic speeds, growth rates, and the ability of a disturbance to grow during this short interval require a coupled perturbation model for the moving neutral material, scalar and gauge field.

## Reproduction

Run `python -I check.py --carry ../supply/carried.json --allocated ../supply/allocated.json --density ../density/results.json --output reproduced.json` in this directory. The independent solver reads the inherited endpoint parameters and transported source phases. It uses the proper-time artifact only to compare event times, radii and classifications after its own integration.
