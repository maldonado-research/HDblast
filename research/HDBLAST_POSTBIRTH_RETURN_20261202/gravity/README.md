# Can the original radius history satisfy the scalar gravity equations with the measured particles?

We keep the parent shell radius, its expansion rate and its neutral matter on their original time histories. We replace the charged fluid with the simulated particles and their measured electromagnetic fields. Two parts of the five-dimensional model must then agree if keeping the original expansion is consistent. The wall matter density enters the Friedmann constraint directly, while the radiation pressure and flux in the extra dimension change the gravitational mass term in that constraint. This is a test of a prescribed trajectory. Predicting a new trajectory requires evolving matter and geometry together. [Code](check.py) · [Numerical results](results.json) · [Parent gravity equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp)

## Mass entering the gravity constraint

In parent units write $a$ for the radius, $H=\dot a/a$, $e$ for total matter energy density and $\mu$ for the bulk mass at the shell. The parent equations give

$$
H^2=e(2+e)+\mu/a^4-1/a^2,\qquad
\dot\mu=-4a^4[H N+(1+e)\Phi].
$$

Here $I$ and $O=E-I$ are the physical inward and outward characteristics, $N=|I|^2+|O|^2-|B|^2/2$ is the normal pressure and $\Phi=|I|^2-|O|^2$ the signed inward flux. Products of orthogonal field components are summed in the collective field normalization. The kinetic energy density and the particle rest density together give the gas contribution to $e$. The shell field energy is $K(|E|^2+|B|^2)/2$. In the charged fluid, the recorded temperature parameter $\theta$, bulk four-velocity component $u$, rest density $n$, and enthalpy per unit mass $h=5\theta/2+\sqrt{1+9\theta^2/4}$ give $e_g=n(h\gamma-\theta/\gamma)$ with $\gamma=\sqrt{1+u^2}$. The code checks this reconstruction against the recorded intrinsic energy.

Let $\delta$ denote the replacement minus the original fluid parent. The original gravity calculation contains its collective axial field. The transverse probes are passive there. We include their energy in the replacement and use the same model normalization that produced the particle energy budget. At the first time step we choose $\delta\mu_0=-a_0^4\delta e_0(2+2e_0+\delta e_0)$ so both models start with the same $a$ and $H$. The dimensionless defect at subsequent times is

$$
R=\frac{\delta e(2+2e+\delta e)+\delta\mu/a^4}{H^2}.
$$

We integrate the difference of the two mass laws to obtain $\delta\mu$. The signed defect is the excess of the predicted right-hand side over the supplied $H^2$, divided by $H^2$. A trajectory satisfying both equations would give zero up to numerical errors. We also integrate each absolute mass law separately, and verify that subtracting the reconstructed parent defect gives the same result.

| Finest radial grid, return active | Original amplitude | Stronger amplitude |
|---|---:|---:|
| Matter term in $R$ at endpoint | +8.835% | +0.01152% |
| Mass term in $R$ at endpoint | −6.715% | −0.01485% |
| Net $R$ with matched initial expansion | **+2.120%** | **−0.00333%** |
| Net $R$ with identical initial bulk mass | +2.211% | +0.0187% |
| Returned kinetic case minus fluid with the same passive transverse probes | +2.140% | +0.00124% |

The weak probe energy makes the initial mass convention consequential for the sign of the small stronger-run defect. The last row uses the same probe fields at formation in both cases. Subtraction cancels the choice of initial mass correction. For the original launch, turning on radiation return changes $R$ at the finest endpoint by only −0.00061 percentage points. Replacing the fluid by individual particles and coupling them to the shell field accounts for nearly all the larger mismatch in that run. Neither percentage directly measures how much the radius or expansion rate would change in a fully coupled solution. The full anisotropic gravitational response would also depend on the angular stresses beyond their trace.

## Independent pressure check

The shell matter conservation equation is $\dot e+3H(e+p)=2\Phi$, where $p$ is one third the spatial stress trace. Eliminating $\Phi$ from the derivative of the Friedmann constraint and the mass law gives a second way to calculate the same defect. Define $W(e,p)=e-e^2-3(1+e)p$. With the matched initial condition the integral is

$$
a^4 H^2 R=2\int a^4H\,[\delta W-2\delta N]dt.
$$

We recover the original $p$ from the acceleration equation on the fine native time knots, including $\dot H$, and measure the replacement using the actual gas stress trace and one third of the electromagnetic energy. Independently, every massive kinetic sample obeys $0\le e_g-3p_g\le n$ in the shell frame, with $n$ the local rest mass density. These inequalities bound the pressure-based result even without knowing individual momenta. Diagnostics record the calculated defect, the moment-based interval, and disagreement between the pressure and mass routes over time. Particle creation is sampled and field histories are discretized, so small mismatches between these calculations are expected. [Parent mass and pressure equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp) · [Kinetic pressure measurements](../particles/)

The analysis uses the same 12 paired cases and all of their wall time steps. The recorded controls include the original fluid alone, that fluid with passive transverse fields, kinetic fields with fixed inflow, and kinetic fields with return. Allowing an arbitrary mass shift at every step could trivially make $R$ vanish. The mass here follows its transport equation throughout.
