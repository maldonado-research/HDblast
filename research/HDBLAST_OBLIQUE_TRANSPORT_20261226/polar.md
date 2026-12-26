# An independent calculation in polar coordinates

[Study](README.md) · [Program](polar.py) · [Steering test](steer.md)

A fixed launch angle changes when the first particles arrive. A wall observer who starts a clock on first receipt can therefore draw a different conclusion about the late pulse from an observer who starts the clock on the same geometrical event in every model. The following calculation tests both comparisons. It uses the radial Einstein constraints in diagonal coordinates, evolves the wall by its acceleration and checks the angular junction separately.

## A single outgoing family

Use unit AdS radius, $G_{ab}-6g_{ab}=6T_{ab}$ and the local metric
$$
 ds^2=-N(t,r)^2dt^2+B(t,r)^{-2}dr^2+r^2d\Omega_3^2,\qquad
 f=B^2=1+r^2-m/r^2 .
$$
On the untrapped branch $N,B>0$. At each event assume a single outward radial velocity $v$ for massless particles and uniform directions in the three-dimensional tangent space. In the orthonormal frame at fixed $r$ let $\rho$ denote energy density, $J=\rho v$ outward energy flux and $P=\rho v^2$ normal stress. Each tangential pressure is $\rho(1-v^2)/3$. This is a distribution concentrated at one angle. The equations apply until a turning point or overlap with a distinct stream.

The radial Einstein constraints and energy transport give
$$
 m_r=4r^3\rho,\qquad m_t=-4r^3NB J,\qquad
 \frac{N_r}{N}=\frac{r+m/r^3+2rP}{f}.
$$
Consequently $m$ is constant on each particle trajectory $dr/dt=NBv$. The geodesic equation for energy $E$ measured at fixed $r$ gives
$$
 \frac{d\log E}{dt}=-vB N_r+v^2 B_t/B.
$$
Since $B_t/B=2r N J/B$, the stress terms cancel exactly. Thus $d\log E/dr=-(r+m/r^3)/f$ and $BE$ is constant. Together with the conserved angular momentum magnitude $\ell$ this yields
$$
 h(m)=\frac{\ell^2}{(BE)^2}=\frac{e^2(1-c^2)}{f_e},\qquad
 v^2=1-h(m)(1+z^2-mz^4),\quad z=1/r,
$$
where $e=1.8$, $f_e=f(m,e)$ and $c$ is the radial cosine at emission. No exterior time-translation symmetry was assumed.

## Inverting the polar time

Write $t=\mathcal T(m,r)$ and $W=-N\mathcal T_m/B$. At fixed $m$, $\mathcal T_r=1/(NBv)$. At fixed $t$, $m_r=-\mathcal T_r/\mathcal T_m=1/(fvW)$. Differentiate $N\mathcal T_m$ along a ray. The two terms with $N_t$ cancel by equality of mixed derivatives, leaving
$$
 \partial_r(N\mathcal T_m)|_m=\frac{N_r}{N}(N\mathcal T_m)+\partial_m(1/(Bv))|_r .
$$
Using $P=v/(4r^3 f W)$ and differentiating the explicit $B$ gives
$$
 \partial_z W|_m=\frac{h_m-h^2 z^4}{2v^3},\qquad
 \rho=\frac{z^5}{4(1+z^2-mz^4)vW}.
$$
This eliminates the lapse from the receiver calculation. The sign $W>0$ orders arrivals at fixed radius.

Let $A=\sqrt{1+e^2}$, $g=3A/e-e/A$, $\Sigma=(A-\sqrt{f_e})/(2e)$ and $F=\Sigma(g-8\Sigma)$. At the [stationary emitter](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md) choose normal stress $P_e=\alpha F$ and hence energy flux $J_e=\alpha F/c$. Time $u$ is emitter proper time. Since $d\Sigma/du=-J_e$,
$$
 \frac{dm}{du}=-4e^3\sqrt{f_e}\,J_e,\qquad
 W_e=\frac{c}{4e^3 f_e\alpha F},\qquad
 h_m=\frac{h}{e^2 f_e}
       +\frac{2e^2 c^2}{4e^3 f_e^{3/2}\alpha F}\frac{dc}{du}.
$$
We integrate $W$ from $1/e$ down to the receiver's inverse radius. The stiff layer has $\alpha=1$. Matching the energy flux to the radial history requires a different pressure, $\alpha=c$, and leaves $\Sigma(u)$ unchanged. These are distinct tests.

## Two clocks for the receiving wall

Start at a [common vacuum time](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) with $m=8$, wall radius 2, wall tension $T=9/8$ and no received radiation. The clock $\tau$ vanishes where the first radial light signal from launch would reach the wall. To locate this event, begin with the vacuum lag $\int_e^2 dr/f$. With $a$ the wall radius, $z=1/a$, $D=1+z^2-mz^4$ and $H=d\log a/d\tau=\sqrt{T^2-D}$ in vacuum, integrate
$$
 \frac{d\,\mathrm{lag}}{d\log a}=\frac{z}{D}(1-T/H)
$$
until the lag vanishes. This gives $a_0\simeq2.46674813$. At that radius the leading angled particles still have vacuum lag
$$
 \int_e^{a_0}\frac{1/v-1}{f}\,dr=\int_{1/a_0}^{1/e}\frac{h}{v(1+v)}\,dz.
$$
Integrate the lag again with derivative $z(1/v-T/H)/D$. Its zero determines the first particle receipt at $\tau_f$. In all cases the gap ahead of the leading particles is vacuum.

After contact take $Y=a^4\mathscr R$ for radiation density $\mathscr R$, $S=T+\mathscr R$, $\beta=H/S$, $\gamma=S/\sqrt D$. Adding both faces in the rest frame of the wall gives energy flux $Q$ and the sum of normal stresses $P_w$,
$$
 Q=2\rho\gamma^2(v-\beta)(1-v\beta),\qquad
 P_w=2\rho\gamma^2(v-\beta)^2 .
$$
The two tractions are opposed. Their sum in this equation denotes the sum of pressure magnitudes in the reflection-symmetric junction. The net vector force cancels by symmetry. Dots use $\tau$. The system integrated with independent variable $\log(a/a_0)$ is
$$
 \dot m=-\frac{\gamma(1-\beta/v)}{BW},\quad
 \dot Y=Q a^4,\quad
 \dot H=-4S\mathscr R+z^2-2mz^4-P_w .
$$
For example, the last equation follows by differentiating $H^2=S^2-D$ with the first two and $\dot z=-Hz$. We check $H^2=S^2-D$ throughout. Integrating received heat and pressure work separately verifies $\Delta(zY)=\int (a^3 Q-H zY)\,d\tau$. For each arriving packet its energy relative to emission is $\sqrt{f_e}\gamma(1-v\beta)/B$. Multiplying this by the two-sided emitted energy $-dm/(2\sqrt{f_e})$ recovers $a^3 Q\,d\tau$. Finally, integration of the emitter clock must recover the mass from the exact density
$$
 \Sigma(u)=\frac{g}{8+(g/\Sigma(0)-8)\exp(g\alpha u/c)}
$$
for constant $\alpha/c$.

## Example results

Use a one-unit exposure opening at $t_1=3.671418026706$ on the common clock or at $\tau_f+t_1$ when resetting to each model's first receipt. Normalize all entries to the uninterrupted radial reference at the same time on its own clock. Its mean flux is $8.39788543\times10^{-7}$. The density is taken at closing.

| Emitter | $c$ | $\tau_f$ | Common mean ratio | Common density ratio | Reset mean ratio | Reset density ratio |
|---|---:|---:|---:|---:|---:|---:|
| Stiff | 0.99 | 0.011874 | 1.015730 | 1.008249 | 0.984725 | 0.984546 |
| Stiff | 0.965790 | 0.044729 | 1.056824 | 1.026705 | 0.940316 | 0.938719 |
| Stiff | 0.95 | 0.070033 | 1.086414 | 1.037384 | 0.904812 | 0.901633 |
| Matched power | 0.99 | 0.011874 | 1.011042 | 0.997879 | 0.980205 | 0.974425 |
| Matched power | 0.950867 | 0.068550 | 1.056824 | 0.982849 | 0.884228 | 0.856882 |
| Matched power | 0.95 | 0.070033 | 1.057895 | 0.982378 | 0.881727 | 0.853938 |

The two numerical matches use different launch angles. The common-clock mean rises in these examples, while the mean measured from first receipt falls. At the two matches the common-clock closing density changes in opposite directions. A [time-varying angle](steer.md) can keep the first receipt fixed and remove this particular ambiguity.

Run **python3 -IB polar.py** with NumPy and SciPy. The program doubles quadrature order from 16 to 32 and halves the maximum step in log radius from $1/24$ to $1/48$. The largest scaled change is below $10^{-9}$, and the absolute angular junction, energy and source mass residuals are below $10^{-10}$. Root finding brackets a numerical match between $0.95$ and $0.99$ in each common-clock family. It does not prove uniqueness or give certified errors. The assumed angular distribution, absorbing radiation law and surface stresses would need microscopic justification.
