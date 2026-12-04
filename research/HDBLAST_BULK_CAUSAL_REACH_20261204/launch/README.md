# When can one bulk flash reach the whole shell?

One sufficiently early central flash can reach the entire shell simultaneously in an exact five-dimensional control geometry. A flash turned on at the center when the shell has already reached radius 120 misses it forever. The distinction comes from the launch time and location, even at identical light speed. The example uses a transparent regular bulk and defines geometric causal access. Energy deposition would additionally require an emitted field, its propagation and its interaction with the shell.

## Geometry and clocks

Use a length unit equal to the anti-de Sitter curvature radius and set the speed of light to one. Set bulk mass, spectator matter and flux to zero, and retain the constant non-tension density $V=0.111$. The static bulk factor is $f=1+r^2$. The closed-shell constraint and shell proper-time normalization give

$$
 s=V(2+V),\qquad \dot a^2=sa^2-1,\qquad
 \dot T=\frac{(1+V)a}{1+a^2}.
$$

Choose the origin of global time $T$ and shell proper time $\tau$ at the minimum radius $1/\sqrt{s}=2.06583$. The shell expands as $a=\cosh(\sqrt{s}\,\tau)/\sqrt{s}$. Introduce the optical radial angle $\rho=\arctan r$ and $k=\sqrt{s}/(1+V)$. The global geometry is conformal to time times a unit four-dimensional hemisphere, whose spatial metric is $d\rho^2+\sin^2\rho\,d\Omega_3^2$. The shell obeys

$$
 T(a)=\arctan\frac{\sqrt{sa^2-1}}{1+V},\qquad
 \cos\rho(a)=k\cos T,\qquad T_\infty=\pi/2
$$

on its expanding branch. Its contracting continuation uses negative $T$. Global time is the proper clock of a static central emitter. The launch time for a displaced emitter below is given in the same global coordinate. The four radii are copied from the two parent preparations on their two fine grids. The constant-density, zero-mass shell passes those radii with its own clock. The parent simulations had additional matter, mass, an emitter on a finite outer collar, and a different contracting history. [Endpoint records](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Prior energy budget](../../HDBLAST_PLATEAU_ENERGY_RELEASE_20261204/budget/)

## Retarded angular coverage

A point at $(T_s,\rho_s)$ emits in every direction. To reach an element of the shell at polar separation $\theta$, a direct bulk null ray travels the optical distance

$$
 d=\arccos[\cos\rho_s\cos\rho(T)+\sin\rho_s\sin\rho(T)\cos\theta].
$$

That element has received the first signal by time $T$ if $d\le T-T_s$. The equality gives first arrival. Because the shell is timelike, $T-d$ strictly increases along each comoving shell worldline. The shortest arc remains in the closed optical hemisphere. It also stays on the interior side up to first contact for an interior point source. Along the great-circle arc of length $\ell$, both $\cos(T_s+\ell)$ and $\cos\rho(\ell)$ are linear combinations of $\cos\ell$ and $\sin\ell$. Their difference $\cos(T_s+\ell)-\cos\rho(\ell)/k$ starts negative in the interior, vanishes on the shell, and consecutive zeros are separated by $\pi$. A shortest arc with length below $\pi$ cannot have crossed the shell earlier.

At a specified reception time the reachable directions form a cap with opening angle $\theta_{\max}$. Its comoving volume fraction is $[\theta_{\max}-\sin(2\theta_{\max})/2]/\pi$. This is the fraction ever reached up to that time. A short flash sweeps through those directions at their respective first-arrival times. The calculation does not assume simultaneous heating or continued emission after first arrival.

As $T$ approaches $\pi/2$, the optical distance tends to $\arccos(\sin\rho_s\cos\theta)$. For a displaced point, the conditions for finite arrival on the half-volume boundary and at the farthest point are therefore $T_s<0$ and $T_s<-\rho_s$, respectively. Equality is approached only at infinite shell proper time. For a centered source ($\rho_s=0$) all directions coincide in arrival time. A central flash at the bounce or later gives zero finite arrivals. An interior event in the contracting branch with $T_s<0$ can be in causal contact with every direction; the times for a particular flash follow from the equality above. The proof concerns the unperturbed constant-potential spacetime on both sides of its minimum radius.

| Source radius | Launch $T_s$ | Radius at first arrival | Radius when half has been reached | Radius when all have been reached | Limiting fraction ever reached |
|---:|---:|---:|---:|---:|---:|
| 0.35 | −0.45 | 2.244 | 3.306 | 11.510 | 100% |
| 1 | −0.2 | 2.091 | 8.033 | unreachable | 67.648% |
| 1 | 0 | 2.246 | approached at infinite time | unreachable | 50% |
| 1 | +0.2 | 2.645 | unreachable | unreachable | 32.352% |

So a single event can contact the whole shell in this example, provided it occurs early enough. The model has not supplied an earlier source history or a physical reason for one of these particular launch times. [All trajectories and horizon cases](results.json)

## Late point source versus an extended luminous region

At $a_0\simeq120$, the remaining global time is only $\Delta T=0.0191266$. Even outward radial light from a point of radius $r_s$ requires $\arctan r_s > \pi/2-\Delta T$ for finite first contact, hence $r_s>\cot(\Delta T)\simeq52.2767$ on the interior side. A point at $r_s=0.75a_0\simeq90$ reaches the nearest shell element by $a=161.575$ but can ultimately reach only $8.008\times10^{-7}$ of the comoving shell volume. A point on the shell itself can reach at most $1.083\times10^{-6}$ in this pure-vacuum example. Its bulk horizon angle agrees with the intrinsic light cone, $\arcsin[1/(a_0\sqrt{s})]$.

A simultaneously emitting optical ball of radius $\delta$ has minimum distance $\max(0,d-\delta)$ from the receiver, provided the whole initial ball is available and inside the shell. As an example, a centered luminous region extending to $r=2a_0/3\simeq80$ at the radius-120 launch reaches every direction by $a=195.430$ via its outer surface. That region is already populated at all angles at the common emission time. Its preparation cannot be inferred from the success of the outgoing rays.

## How much of an isotropic flash actually strikes the shell?

A static source at $r_s>0$ emits a brief, isotropic, equal-photon-energy pulse. Let $\alpha$ be the photon's initial angle from the outward radial direction and $u=\cos\alpha$. Along its optical geodesic, $\cos\rho(\ell)=\cos\rho_s\cos\ell-\sin\rho_s u\sin\ell$ and $T=T_s+\ell$. Intersecting this ray with $\cos\rho=k\cos T$ gives its first positive contact length for a point strictly inside the shell,

$$
 \ell=\operatorname{atan2}\left(\cos\rho_s/k-\cos T_s,\;\sin\rho_s\,u/k-\sin T_s\right).
$$

Finite reception requires $T_s+\ell<\pi/2$, equivalently $u>\tan T_s/r_s$. The beam angles live on a three-sphere in four spatial dimensions, so their normalized measure is $(2/\pi)\sin^2\alpha\,d\alpha$. This gives the share of the source's photons that cross the shell. To sum their incident energies, the integrand is also weighted by the frequency ratio measured by the static emitter and comoving receiver,

$$
 g=\sqrt{1+r_s^2}\,\frac{(1+V)a-\dot a\cos\beta}{1+a^2},\qquad
 \cos\beta=\frac{\cos\rho_s\sin\ell+\sin\rho_s\,u\cos\ell}{\sin\rho(T_s+\ell)} .
$$

Here $\beta$ is the arrival direction relative to outward radial motion in the local static frame. The code checks $g$ against nearby crests on the receiver’s proper clock and verifies the energy integral with two quadratures. This sum counts energy in each receiver's local frame at the instant the ray reaches it. These receiver events can occur at different times.

| Static point flash | Fraction of shell eventually reached | Fraction of isotropically emitted photons crossing shell | Sum of local energies on arrival / total energy at emission |
|---|---:|---:|---:|
| $r_s=0.35,\;T_s=-0.45$ | 100% | 100% | 23.069% |
| $r_s=1,\;T_s=-0.2$ | 67.648% | 62.816% | 24.429% |
| $r_s=1,\;T_s=+0.2$ | 32.352% | 37.184% | 8.717% |
| $r_s\simeq90$, launched when $a\simeq120$ | 0.0000801% | 15.222% | 3.956% |

In the late example a substantial fraction of the emitted photons can cross the shell, with their arrival directions confined to a tiny patch. Geometric access and the summed incident energy leave the local absorption, spectral redistribution and any release of stored shell energy to be computed. All rays propagate as test particles on the specified background.

## What energy does a central flash carry on arrival?

A radial null ray emitted from the static center at $T_s=T(a)-\arctan a$ reaches every shell element at the same radius. Neighboring signals satisfy

$$
 \frac{dT_s}{d\tau}
 =\frac{(1+V)a-\dot a}{1+a^2}
 =\frac{1}{(1+V)a+\dot a}
 =\frac{\omega_{\rm shell}}{\omega_{\rm center}} .
$$

A pulse aimed at radius 120 must leave at $T_s=-0.0107935$, before the bounce. Its photons reach the comoving shell with **0.52247%** of their emitted central energy each. For receipt one e-fold later, at $a=e\,a_0$, emission must occur at $T_s=-0.00397048$ with a received energy per photon of **0.19220%**. Delivery between those radii corresponds to a central emission window of 0.0068230 curvature-radius light-travel times.

For isotropic emission of a narrow pulse in the geometric-optics limit, with photon number conserved and every photon crossing the transparent bulk once, the energy crossing the shell per unit proper three-volume is $E_{\rm center}(\omega_{\rm shell}/\omega_{\rm center})/(2\pi^2a^3)$. At radius 120 this is $1.532\times10^{-10}$ per unit emitted central energy in the model units. Absorption efficiency and the energy threshold of a catalytic transition require a shell interaction. A source massive enough to alter the background would also change these redshifts and travel times.

## Numerical checks

The calculation integrates the timelike trajectory in its own proper time and compares it with the optical trajectory. It independently integrates the great-circle geodesic equation for displaced endpoints, measures cap volumes by angular quadrature, checks forward arrivals against retarded emission times, and matches the on-shell horizon to the intrinsic result. All results use the registered parent plateau value and measured endpoint radii. [Reproducible calculation](check.py) · [Numerical results](results.json)
