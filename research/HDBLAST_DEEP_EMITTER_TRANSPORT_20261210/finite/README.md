# Finite emission and capture by a gravitating receiver

Two identical dust sources, one in each reflected bulk, emit identical trains of outward radial null radiation. The shells start at rest on the same Schwarzschild–AdS static-time slice, in units of the tuned receiver tension and AdS radius. Each separate source is at the maximum untrapped radius allowed by its original energy, so its interior is vacuum AdS with mass parameter zero. The initial gap mass is 4. The receiving shell starts empty at radius 2. It perfectly absorbs the incident beams into a homogeneous radiative fluid with pressure equal to one third of its energy density. This is a specified absorbing boundary model. It assumes the conversion into local radiation and does not calculate scattering, particle creation or a temperature.

## Before the leading ray arrives

The receiver evolves in vacuum as $a^2=4-\tau^2$. In the static gap, the outgoing coordinate $u=T-r_*$ uses $dr_*/dr=1/f$, $f(r)=1+r^2-4/r^2$. Normalize $u=0$ on the ray emitted from the source at its initial event. The finite radial integral $r_*(2)-r_*(R_0)=0.549203$ sets the first arrival, after advancing the receiver's clock using $du/d\tau=1/(a+\dot a)$. The ray first reaches the receiving shell at $\tau=0.91157641$, radius 1.78017652 and expansion rate $H=-0.28765170$. A pulse starting at the donor at time zero therefore reaches a shell already in contraction.

## One outward-radiating dust source

Let $s$ be proper time on one source, $R$ its radius, $v=dR/ds$, $E$ its proper energy per unit solid angle, and $P=-dE/ds$ its outward luminosity. The exterior is outgoing five-dimensional Vaidya–AdS, with line element $-fdu^2-2\,du\,dr+r^2d\Omega_3^2$ and $f=1+r^2-\mu(u)/r^2$. The ordinary timelike source Israel matching and its outgoing null coordinate give

$$
\beta_i=\sqrt{1+R^2+v^2},\qquad \beta_g=\beta_i-2E/R^2,\qquad B_s=\beta_g+v=(du/ds)^{-1}.
$$

Both signed normal factors are positive on the tested exterior. The angular junction therefore fixes $\mu=4E\beta_i-4E^2/R^2$. The one-sided local null luminosity is $P=-(d\mu/du)(du/ds)^2/4$. This normalization follows from the radial field equation $T_{uu}/\lambda=-(d\mu/du)/(4r^3)$ in the units $\kappa_5^2\lambda L=6$. Hence $d\mu/ds=-4PB_s$. Differentiating the angular junction yields the dust acceleration, including radial recoil,

$$
\frac{dv}{ds}=-R-\frac{2E\beta_i}{R^3}-\frac{\beta_i P}{E}.
$$

The temporal Israel equation also checks the acceleration at $v=0$, where differentiating the angular condition alone loses an equation. The normal acceleration on the inner face is $(dv/ds+R)/\beta_i=-2E/R^3-P/E$. On the gap face it is $(dv/ds+R+\mu/R^3+2P/R^2)/\beta_g=2E/R^3-P/E$. The $2P/R^2$ term is the retarded Vaidya metric derivative $(\partial_u f)(du/ds)^2/2$. Their difference is $4E/R^3$, the required temporal jump for pressureless matter. In vacuum ($P=0$) the gap mass is constant. The solver advances $R,v,\mu$ and independently recomputes both angular junctions at all reported times. The emitting shell has zero tangential pressure. A realistic power source with substantial internal stresses could have a different proper trajectory and power history.

## Mapping the same ray to the receiving shell

At the receiving shell define $B_w=a(1+e)+\dot a=a(1+e+H)$ with $e$ the energy density above tension. The source time $s$ and receiver time $\tau$ label distinct events on a single null surface $u$. The frequency ratio of a radial photon is $g=\omega_w/\omega_s=B_s/B_w$. Neighboring rays obey $d\tau/ds=1/g$. The incoming flux summed over the two faces is $F=2P g^2/a^3$. During emission the receiver evolves according to

$$
\frac{da}{d\tau}=aH,\qquad \frac{de}{d\tau}=-4He+F,\qquad
\frac{dH}{d\tau}=a^{-2}-4(1+e)e-2\mu/a^4-F .
$$

The incoming beams contribute positive normal pressure. In the adopted branch this gives a negative contribution to $dH/d\tau$. The energy incident on the receiver, per unit solid angle of the receiver, is $W=\int a^3F\,d\tau=2\int P g\,ds$. Comparing $W$ with $2\int P\,ds$ uses both tubes and counts the receiver once. Contraction performs pressure work, so the energy of radiation resident on the shell satisfies $a^3e=W-\int a^3He\,d\tau$. Multiplying the continuity equation by $a^4$ yields a second check, $a^4e=2\int aP g\,ds$.

Together with the Friedmann constraint the acceleration law gives $\ddot a/a=-e^2-(1+e)2e-\mu/a^4-F$. It is strictly negative in the computed exterior. Positive proper energy, $\beta_g>0$, and the signed source constraint imply $\mu=4E(\beta_g+E/R^2)>0$. Under the chosen absorption and material law the pulse deposits radiation while the receiver continues contracting.

## Registered pulse trains

For a source duration $T=N(2\pi/\Omega_1)$ use $z=s/T$ and emit $P=140\alpha U_0 z^3(1-z)^3/T$ for $0\le z\le1$. The emitted fraction of the initial proper energy is $\alpha$. The law specifies the total energy loss and its proper-time profile; a microscopic driving mechanism still needs to supply that law. The calculation covers $N=1,4,8$ and $\alpha=0,0.01,0.1,0.5,0.9$ at each duration. Every train completes in the exterior with the shells distinct. The nonzero cases deliver 17.14% to 32.91% of the two sources' emitted proper energy to the perfectly absorbing shell.

| Fraction emitted | Fast periods | Received energy $W$ | $W/(2\alpha U_0)$ | Arrival of tail, radius | Expansion rate at tail |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 1 | 0.006438 | 0.32908 | 1.77364 | −0.29494 |
| 0.10 | 8 | 0.057990 | 0.29644 | 1.71649 | −0.35897 |
| 0.50 | 4 | 0.236579 | 0.24187 | 1.73602 | −0.37197 |
| 0.90 | 8 | 0.301742 | 0.17139 | 1.35356 | −0.87722 |

For the last row contraction adds 0.088421 units of pressure work, leaving $a^3e=0.390163$. The proper-frequency ratio declines from 0.333327 at first arrival to 0.016134 at the tail. The bulk mass parameter at the tail is 3.275867. The no-emission control keeps the receiver empty and the gap mass fixed. The most demanding nominal mass/energy consistency error is below $4.1\times10^{-10}$ on the declared monitoring grid. A separate receiver-clock calculation and short-pulse checks are included in the parent study.

## When does the outgoing exterior end?

There is an exact monotone for an outward-emitting dust shell with positive residual energy and an empty AdS interior. Define $L_s=(\beta_i+v)/E$ and $b=B_s/E=L_s-2/R^2$. The proper-time equations give

$$
\frac{dL_s}{ds}=-\frac{R}{E}-\frac{2EL_s}{R^3},\qquad
v=\frac12\left[EL_s-\frac{1+R^2}{EL_s}\right],\qquad
\frac{db}{ds}=-\frac{1}{E}\left[R+\frac{2(1+R^2)}{L_sR^3}\right] <0 .
$$

The luminosity cancels explicitly from $db/ds$ while the remaining energy and trajectory still vary with the pulse. When $b=0$ and $v<0$, the signed exterior root equals $-v$ and $f(R,\mu)=0$. This defines a marginal source sphere. An integration in the source's proper time and variables $(R,b)$ locates it without dividing by $B_s$. The common outward-coordinate calculation reports a separate stop at $\min(B_s,B_w)=10^{-6}$ if reached. Photon transport through a future horizon would require a further spacetime extension and different coordinates.

The monotone also places a sharp limit on the change of the gap mass for any nonnegative luminosity history with these initial conditions. Since $d\mu/ds=4Eb\,dE/ds$ and $b\le b_0=B_{s0}/E_0$, integration up to any exterior emission cut gives

$$
0\le\mu_0-\mu(s)\le 2E_0B_{s0}\left[1-\left(\frac{E(s)}{E_0}\right)^2\right].
$$

Here $B_{s0}=0.42269435$. Even as the remaining source energy approaches zero, the gap mass stays above **3.17311250**. Shortening the pulse at fixed fractional release makes $b$ approach its initial value uniformly and approaches equality. The bound applies to the geometric mass change. Computing the local energy received also requires the receiver's clock factor. All twelve nonzero nominal pulses respect the bound.

Releasing 99% of the original rest energy gives an exterior tail for one period and received energy 0.323478. For four and eight periods, the source first reaches $f=0$ after 91.30% and 84.77% of the scheduled proper duration, with 0.001567 and 0.012375 energy units per source still scheduled for emission. These are source-local marginal surfaces. The receiver figures for these runs end at its last resolved common ray. No global event horizon or final fate is inferred.

From the repository root run `python -I -B research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/finite/check.py --research research --output /tmp/deep-emission.json`. [Equations and solver](check.py) · [All trajectories and diagnostics](results.json)
