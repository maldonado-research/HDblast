# What the first wave changes on the shell

The simulations let a proposed source change the geometry, the incoming electromagnetic field, and the shell material together. Here we reconstruct one early response from the measured wall field. The shell driver is a scalar field $\phi$. Write $a$ for the shell radius, $t$ for its proper time, $E$ for its electric field, and $P=a^3\dot\phi$ for the scalar momentum per unit comoving volume. The calculation starts with zero scalar momentum and magnetic field. Up to $T=0.010$, the driver remains below the first slope of its potential and there is no neutral population.

The model's Maxwell and scalar equations on this interval give

$$
B(t)=\frac{2}{a(t)^2}\int_0^t a(s)E(s)\,ds,\qquad
P(T)=\frac12\int_0^T a^3 K_{,\phi}(E^2-B^2)\,dt.
$$

The factor two is the wavenumber of the registered axial mode. The scalar-dependent coefficient $K$ stops varying at $\phi_c\simeq 0.000476289$ on this branch. Here $P$ remains constant from that crossing through $T$. Integrating the two measured field terms independently lets us compare their sum with the evolved momentum. [Reconstruction](check.py) · [All trajectories](results.json)

## Compare the two histories at the same stage of scalar motion

On the first monotone rise from zero to $\phi_c$, the same equations give

$$
\frac{dP^2}{d\phi}=a^6 K_{,\phi}(E^2-B^2).
$$

For two pulses let $G=a^6$, $F=E^2-B^2$, let $\Delta$ denote changed minus original, and let an overbar denote their arithmetic mean at the **same** $\phi$. The product difference is exactly $\Delta(GF)=\bar G\Delta F+\bar F\Delta G$. It follows that

$$
\frac{P_1-P_0}{P_0}
=\frac{\int_0^{\phi_c} K_{,\phi}(\bar G\,\Delta F+\bar F\,\Delta G)\,d\phi}
{P_0(P_1+P_0)}.
$$

At the original energy budget on the native grid, shortening the pulse by 1% increases the early momentum by **0.04243%**. Lengthening it by 1% decreases it by **0.04746%**. Comparing at the same $\phi$, the field terms contribute approximately +0.04249% and −0.04752%, respectively. The direct radius terms contribute −0.0000562% and +0.0000551%. The coupled geometry also affects the field measured at the shell. These terms identify where the difference occurs along the two simulated histories. Predicting particle formation still requires following the later motion. [Numerical components and residuals](results.json) · [Later scalar evolution](../mechanism/)

The companion decomposition in the numerical record compares at equal wall time. It integrates $\bar W\Delta F+\bar F\Delta W$ for $W=a^3K_{,\phi}/2$. Following equal times or equal scalar values gives the same net momentum change to the recorded integration accuracy. The separated terms depend on that choice. Absolute residuals are normalized to the original momentum so that identical inputs have a well-defined comparison.
