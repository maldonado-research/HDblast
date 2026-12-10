# Resting and inward sources throughout the ordinary neutral family

Moving an initially resting emitter closer to the receiver changes the first-light time. Varying its energy or the initial shell size changes its gravity. Within the spherical family below, **none of these choices can turn the initially empty, contracting receiver back to expansion**, even if the receiving matter has vacuum-like pressure. The obstruction follows from a source mass bound that can be checked on the launch slice.

## Geometry and local conservation

Set the AdS radius to one and tune the positive receiver tension so that the effective four-dimensional cosmological constant vanishes. There are two identical spherical bulks. Each contains an emitting timelike shell inside the closed absorbing receiver. Initially a static neutral Schwarzschild–AdS gap with mass parameter $M$ separates them. The interior mass $I$ is constant and nonnegative. The ordinary normal points to increasing radius on both sides of each emitter. Initial events lie on a common static slice, and radiation starts there or later. The argument applies while the shells are distinct, timelike and joined by outgoing rays through their untrapped exterior.

Use $f_j(r)=1+r^2-j/r^2$ and source proper time $s$. At radius $R$ put $v=dR/ds$, $A_i=R+I/R^3$, $\beta_i=\sqrt{v^2+f_I(R)}$, and $E=R^3\Sigma/\lambda>0$, the local source energy per unit solid angle. The instantaneous exterior mass $\mu$ on an outgoing null cut starts at $M$. The positive ordinary roots, source clock and angular junction satisfy

$$
\beta_g=\beta_i-2E/R^2,\qquad B_s=\beta_g+v>0,\qquad
\mu=I+4E\beta_i-4E^2/R^2.
$$

Write $w_s=p_s/\Sigma$ for the ratio of source surface pressure to source density and $P\ge0$ for the outward proper luminosity into this gap. The local surface first law, exterior mass loss and temporal junction give

$$
E'=-P-3w_s Ev/R,\qquad \mu'=-4PB_s,\qquad
v'=-A_i+\beta_i[-P/E-2E/R^3+3w_s\beta_g/R].
$$

Primes here denote $d/ds$. For $v\ne0$ the third equation follows by differentiating the angular condition and inserting the two energy equations. At rest the ordinary temporal junction fixes the regular acceleration. Explicitly the outer and inner normal accelerations are $(v'+R+\mu/R^3+2P/R^2)/\beta_g$ and $(v'+A_i)/\beta_i$. Their difference is $(4+6w_s)E/R^3$, the Israel jump for an isotropic three-dimensional surface in these units. This gives the displayed temporal equation also at $v=0$. [Earlier radiation and source junctions](https://github.com/maldonado-research/HDblast/blob/28740381587f2516dfdbfa54385980c0186a725a/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/finite/README.md)

## The mass that remains in each gap

Define $J=\mu-2EB_s=I+2E(\beta_i-v)$. Differentiating with the preceding equations cancels the luminosity,

$$
J'=2E\left[A_i+2E(\beta_i-v)/R^3
                   -3w_s(\beta_i-v)B_s/R\right].
$$

Thus $J'>0$ for a pressureless emitter. The same inequality holds for any nonpositive isotropic source pressure, including varying tension, with the full source work term retained. Since $\mu=J+2EB_s>J$, the exterior mass obeys

$$
\mu\ge m=J_0=I+2E_0(\beta_{i0}-v_0),\qquad
2m-M=I+4E_0^2/R_0^2-4E_0v_0.
$$

For dust, the residual source fraction $x=E/E_0$ strengthens the bound. In fact $b=B_s/E$ obeys

$$
b'=-(R+I/R^3)/E-2(\beta_i-v)/R^3<0,\qquad
\mu\ge m_x=m+(M-m)x^2 .
$$

The second inequality follows by integrating $d\mu=4Eb\,dE$ from $E_0$ down to $E$. At fixed $0<x<1$, increasingly brief emissions approach $m_x$. In source rapidity coordinates $\beta_i\pm v=\sqrt{f_I}\,\exp(\pm\eta)$, the leading impulse gives $d\eta=dE/E$ and $R$ remains at its launch value to leading order. Consequently $B_s/E$ tends to its initial value throughout the flash. The $x=0$ formula is a limiting mass floor. A timelike emitter must retain positive energy. Only the dust formula uses $E'=-P$.

## Why a resting source fails at every radius

Let $a_0$ be the radius of the empty receiver at rest. Its constraint fixes $M=a_0^2$. Before first light its material density and pressure vanish. The contracting solution is $a^2=a_0^2-\tau^2$ on its proper clock. At first light $a_1<a_0$ with $H_1<0$, where $H=\dot a/a$. Let $e,p$ denote the normalized isotropic material density and pressure of the receiver after absorption. Assume positive total density including the tension, $1+e>0$, and $e+p\ge0$. For total absorbed flux $F\ge0$ summed over both faces, the wall equations give

$$
\dot H=a^{-2}-3(1+e)(e+p)-2\mu/a^4-F
       \le(a^2-2m)/a^4 .
$$

Starting at rest, or initially moving inward ($v_0\le0$), the emitter has $2m>M=a_0^2$. While the receiver contracts, $a\le a_1<a_0$. It follows that $\dot H<0$ throughout that interval. A first return of $H$ to zero is impossible by continuity. In particular the claim concerns the fractional expansion rate. The acceleration $\ddot a/a=\dot H+H^2$ is a separate quantity. If communication ends, this comparison alone does not determine the subsequent spacetime. [Receiver conservation equations and null energy condition](https://github.com/maldonado-research/HDblast/blob/28740381587f2516dfdbfa54385980c0186a725a/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/pressure.md)

The dust proof extends to nonpositive source pressure through $J$, with no restriction on the sign of receiving pressure beyond the stated energy condition. Arbitrary positive source pressure needs a new comparison. For example, taking $a_0=2,R_0=1.8,I=v_0=0$ and stiff source pressure $w_s=1$ makes $J'<0$ at launch. This sign reversal alone says nothing about whether a bounce occurs.

## Outward initial motion and finite source depletion

The timing correction strengthens the requirement even for an outward-moving emitter. With $\tau_1$ the first-light time, $a_1^2=M-\tau_1^2$. To escape the preceding mass test at all requires

$$
4E_0v_0>I+4E_0^2/R_0^2+\tau_1^2.
$$

For dust with residual fraction $x$, add $2(M-m)x^2=4E_0B_{s0}x^2$ to the right. For this finite-fraction condition use the minimum remaining fraction allowed over the interval under study. The argument can thus test a prescribed upper limit on total energy emitted.

At fixed $a_0,R_0,I$, changing the launch speed changes the proper source energy required by the junction. It becomes $E_0=(M-I)/[2(\beta_{i0}+\beta_{g0})]$. Write

$$
r(v)=\frac{\beta_{i0}-v}{\beta_{i0}+\beta_{g0}},\quad
m=I+(M-I)r(v),\quad
\frac{d\log r}{dv}=-\frac{\beta_{g0}+v}{\beta_{i0}\beta_{g0}}<0.
$$

The ratio ranges from 1 as $v\to-\infty$ to 0 as $v\to+\infty$. Define $k=(a_1^2/2-I)/(M-I)$. If $k\le x^2$, no finite speed can pass the timing and mass test. If $k>x^2$, put $t=(k-x^2)/(1-x^2)$, $q=(1-t)/t$ and

$$
W^2=\frac{q f_I(R_0)+f_M(R_0)}{q(q+1)},\qquad
v_* = \frac{f_I(R_0)-W^2}{2W}.
$$

This inverts $r(v_*)=t$ using $W=\beta_{i0}-v_*$ and $qW=\beta_{g0}+v_*$. Only $v_0>v_*$ passes the necessary test. The speed $v=dR/ds$ is a proper radial velocity and can exceed one. The local speed measured by a static interior observer is $v/\beta_i$ and has magnitude less than one. Even the optimistic $I=0$, negligible-delay limit has $k\le 1/2$. To pass this screen it is necessary to emit **more than $1-1/\sqrt2\simeq29.29\%$** of the initial dust energy. Passing the screen alone does not determine the subsequent motion.

The accompanying calculation tests 256 choices of radius, mass and remaining energy and compares the explicit speed threshold with scalar root finding whenever one exists. Five finite-duration rapidity integrations check the source mass balance, temporal evolution and monotonic quantity with nonzero interior masses and multiple source pressures. At nonzero interior mass and outward launch speed, four additional runs at successively shorter durations approach the finite-depletion mass floor from above. The numerical control deliberately tests the sign of $J'$ for a positive-pressure source. [Calculation](check.py) · [Numerical record](results.json)
