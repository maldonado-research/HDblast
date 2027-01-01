# How much of a weak thermal flux reaches the shell again?

[Study](README.md) · [Local gravity and grazing limit](feedback.md) · [Transport check](rays.py)

With broadband emission starting at wall time 228, about **1.28%** of the power emitted **at opening** lies in directions that meet the shell again by the original cut. The fraction becomes much smaller for later emissions. Weight the entire interval by the thermal history and account for the energy change on the trip. The resulting first-return energy is about **0.119%** of the emitted comoving energy. Whether it becomes heat is a separate question.

## Approximation

Take the same opening, previous single-spring history and original $H=.01$ cut as in [heat.md](heat.md). Compute the coefficient of small emissivity $\epsilon$ on the unperturbed trajectory. For propagation take the planar pure anti-de Sitter limit in each interior. At opening, $R^{-2}<10^{-54}$ and $m/R^4<10^{-108}$. Very shallow returning rays remain at large radius. This justifies testing a locally planar limit, without bounding all bulk corrections. Ignore wave diffraction, bulk scattering, later visits, the reaction at contact and changes to the geometry. Emissivity is uniform over directions in the available band.

With $Z=R_a/R$ and a corresponding rescaling of the planar coordinates,

$$
 ds^2/L^2=Z^{-2}(-d\eta^2+dZ^2+d\mathbf x^2),\quad
 \dot\eta=Z\sqrt{1+H^2},\quad
 \frac{dZ}{d\eta}=-v,\quad v=\frac{H}{\sqrt{1+H^2}}.
$$

Here $v$ denotes the wall speed, unrelated to the field velocity. The cut and launch are events on the wall. For launch at $e$ and first encounter at $r>e$, define

$$
 \bar v=\frac{Z_e-Z_r}{\eta_r-\eta_e},\quad
 a=\frac{v_e-\bar v}{1-v_e\bar v},\qquad
 b=\frac{\bar v-v_r}{1-v_r\bar v}.
$$

The coordinate slope of the null chord is $-\bar v$. A local Lorentz transformation gives the inward direction cosine $a$ at launch and the outward cosine $b$ at arrival. On this interval $H$ decreases and the wall is convex in $\eta$, so intermediate chord points are inside the retained region. For each launch the arrival integral runs from grazing to the angle arriving at the cut. The latter angle is obtained by setting $r=t_c$.

## Weight directions at launch and energy on return

The normalized half-space power density is $3a\sqrt{1-a^2}\,da$. At fixed $e$ the Jacobian is

$$
 \frac{da}{dr}=\frac{1-v_e^2}{(1-v_e\bar v)^2}
 \frac{(\bar v-v_r)\dot\eta_r}{\eta_r-\eta_e}.
$$

The integrated directional fraction through the cut must equal $1-(1-a_{\max}^2)^{3/2}$. The code checks this identity independently at each launch. The physical energy ratio also includes a factor $Z_r/Z_e$. For **comoving** radiation energy, which weights a ray's energy by the radius, this factor cancels. Writing $\gamma=(1-v^2)^{-1/2}$ gives

$$
 D_{er}=\frac{\gamma_r(1-v_r\bar v)}{\gamma_e(1-v_e\bar v)}
       =\sqrt{\frac{1-a^2}{1-b^2}} .
$$

The second expression follows independently from conservation of tangential comoving momentum. For the angular average $\int_e^{t_c}3a\sqrt{1-a^2}(da/dr)\,dr$ insert respectively $1,D_{er},bD_{er}$ to obtain returning launch weights, incoming comoving energies, and their pressure moments. Integrate these over emission time with weight $e^{4(N_e-N_a)} J_e/(\epsilon r_a)$ using the [thermal flux](heat.md). This counts all rays across the homogeneous shell, including the changing area. The last column is the ratio of integrated, comoving-weighted incident normal pressure to the magnitude of incident energy flux.

| Band | Emitted coefficient | Returning launch share | Returning energy share | Incident pressure / flux |
|---|---:|---:|---:|---:|
| Broadband | 15.29283 | .00119262 | .00119168 | .019576 |
| $\Omega L=1/\tau$ | .763647 | .00014805 | .00014799 | .013987 |

The emitted coefficient multiplies $\epsilon$ in units of the starting comoving radiation energy. The broadband value agrees with four times the unheated exposure in the earlier cooling calculation. It exceeds one because the derivative is evaluated at zero transmission. The result cannot be extrapolated to unit transmission. The returning beam is much more grazing than the emitted beam, whose pressure ratio is $3\pi/16$. Returned energy reduces net loss while both streams add positive normal pressure.

Run [rays.py](rays.py) with the two earlier studies beside this one. It compares LSODA and Radau backgrounds and 36- and 64-point quadratures in both times. Short chords use a local weighted speed average to avoid cancellation. A large-loss model needs transport in its own changing bulk spacetime.
