# Outgoing radiation from the gravitating shell

The opening state supplies the signed oscillator positions and momenta, radius, expansion rate and bulk mass at the first zero of the combined donor current. The six phase coordinates are normalized so that $U_i=U_0(q_i^2+v_i^2)$. For two identical populations we add their emitted powers. The two fast oscillators *within* each population feed a common port and interfere through the sum of their signed currents. The slow oscillator is disconnected from that port. There is no separate emitting tube in this calculation.

## Finite emission law

Use wall proper time $\tau$ from opening and $s=\Omega_1\tau$. For a ramp lasting $w$ fast periods, set $x=\min(1,\max(0,s/(2\pi w)))$ and $b=10x^3-15x^4+6x^5$. The gate has zero first and second derivatives at its endpoints. Adopt the local proper-clock load coefficients $g_1=66.53692346204019$, $g_2=116.64192840712242$, $g_s=0$. Exposing the two faces to a one-way radial load gives

$$
j=\sum_i g_i v_i,\quad O=-b\sqrt{\kappa U_0/(2a^3)}\,j,\quad F=2 O^2 .
$$

Here $F$ is positive energy carried away per physical volume and proper time, summed over the two reflected faces. The normalization and lack of a returning wave specify the assumed load. A receiver at another radius would need a propagation law, boundary data and clock conversion of its own. Local mode evolution is

$$
\dot q_i=\omega_i v_i-Hq_i/2,\qquad
\dot v_i=-\omega_i q_i+Hv_i/2-g_i b^2 j/2 .
$$

Multiplying these equations by $2U_0q_i$ and $2U_0v_i$ and summing gives $\kappa\sum\dot U_i=-3a^3Hp-a^3F$. This relates the damping coefficient directly to the power leaving the shell. Switching on the assumed resistive load withdraws only the recorded outgoing power. A physical device implementing the two prescribed switches would require a microscopic model. The bulk mass and the expansion rate obey

$$
\dot\mu=2a^4(1+e-H)F,\quad
\dot H=a^{-2}-3(1+e)(e+p)-2\mu/a^4-F,\quad \dot a=aH.
$$

The outgoing radiation changes the mass and decelerates the shell. The calculation evolves the wall stress and geometry continuously and keeps separate integrals for high and slow pressure work, outgoing energy, recoil, and the remaining terms in $\dot H$. The solver checks both forms of the junction constraint. Radial null radiation filling the bulk and matter thermalizing on the wall describe different physical outcomes. [Emitting-brane equations](https://doi.org/10.1103/PhysRevLett.89.171301) · [General flux and normal pressure](https://doi.org/10.1103/PhysRevD.68.084006)

## Results and controls

The 20 strong-interaction preparations use both inherited donor angles and ten gravitating geometries. After eight fast periods the remaining slow energies span 0.00062617–0.00067105 per copy. The high modes have depleted below $10^{-8}$ of their starting energy in every case. The largest sampled errors in the gravitational constraint and high-mode work are $8.3\times10^{-12}$ and $2.7\times10^{-11}$ respectively. At contracting two-copy, initial-mass-four preparations the metric function crosses zero. The independently evolved null variables give the crossing times and characterize the marginal spheres. [Independent evolution](../port_audit/README.md)

For example, one initially expanding, one-copy, initial-mass-four center preparation radiates 0.977355 energy per unit solid angle and retains 0.00066752 in its slow mode. Its final mass is 6.44304 and its expansion rate is 0.36422. Keeping the port closed gives zero radiated energy. Halving and doubling the opening time gives radiated energies of 0.977441 and 0.977411. A tighter integration reproduces the one-period result to $1.4\times10^{-13}$ in emitted energy.

A separate pressureless control emits a prescribed pulse of fixed integrated density $d=0.08$. For successively halved pulse widths, the endpoints approach $H_f=H_i-d$ and $\mu_f=\mu_i+2a_i^4(1+e_i-H_i)d$. Reducing the duration from 0.020 to 0.00125 reduces the absolute endpoint errors from 0.00444 to 0.000279 in $H$ and from 0.02051 to 0.001284 in $\mu$. This control tests the impulsive limit independently of the oscillator current. [Computed results](results.json) · [Reproduction script](check.py)
