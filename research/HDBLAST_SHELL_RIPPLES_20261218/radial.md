# A radius that oscillates while the shape grows

[Overview](README.md) · [Static model](vacuum.md) · [Interval check](radial.py) · [Independent check](independent.py)

The cleanest warning about radial stability comes from a nearby equilibrium. Increase the radius from $1.8$ to $1.81$, hold the two vacuum mass parameters at zero and eight and recompute the equilibrium pressure. The new layer passes a radial test at unit squared sound speed. Its quadrupole still grows.

Each row below refers to a separately supported equilibrium. The same linear material slope $C=1$ is used in both sectors of each row. A single material curve connecting the rows is not assumed.

| Radius | $\Sigma$ | $p/\Sigma$ | Radial $s_0^2$ | One positive quadrupole $s_2$ |
|---:|---:|---:|---:|---:|
| 1.80 | 0.202330 | 0.576590 | +0.12599866 | 0.62073569339 |
| 1.81 | 0.197115 | 0.565560 | −0.28000820 | 0.27476587320 |

Rates use shell proper time in units of the AdS light travel time. The negative squared radial exponent gives an undamped linear oscillation. The quadrupole is an independent perturbation. Exact spherical data alone cannot excite it in linear theory.

## Monopole calculation

The scalar degree-zero problem needs its own equations. There is no trace-free harmonic Hessian at this degree. For fixed masses on both sides let $v=dr/d\tau$, $F_\pm=\sqrt{f_\pm(r)+v^2}$. The curvature eigenvalues of the moving shell are

$$
 K^\tau{}_\tau=\frac{\dot v+f_r/2}{F},\qquad K^i{}_j=\frac F r\delta^i_j.
$$

These follow from the [moving junctions](../HDBLAST_EMITTER_LAUNCH_20261218/motion.md) at zero flux. At a static radius $e$ let $a,c$ and primes have the meanings in [the vacuum model](vacuum.md). Define

$$
 B=[1/\sqrt f],\qquad D_1=[a'/\sqrt f],\qquad H_1=[c'/\sqrt f].
$$

The common areal radius perturbation $q$ gives proper normal shifts $q/\sqrt{f_\pm}$. The first variations of the two jumps are $B\ddot q+D_1 q$ and $H_1 q$. The angular junction yields $\delta\Sigma=-H_1 q/2=-3(\Sigma+p)q/e$, consistent with zero-flux conservation. From $\delta p=C\delta\Sigma$,

$$
 B\ddot q+\left[D_1+(2+3C)H_1\right]q=0,\qquad
 s_0^2=-\frac{3H_1}{B}(C-C_*),\quad
 C_*=-\frac{D_1+2H_1}{3H_1}.
$$

Here $B,H_1>0$. The [outward bounds](radial.py) give $1.01049963<C_*<1.01049964$ at $1.8$ and $0.97675274<C_*<0.97675275$ at $1.81$. Thus at $1.81$ every $C_*<C\le1$ gives oscillatory radial motion. The closed interval $[0.98,1]$ is a convenient example. Equality at the threshold permits a secular solution.

For an independent check at $C=1$, integrate conservation with the local linear law $p(\sigma)=p+\sigma-\Sigma$ and solve the angular jump for the speed,

$$
 \sigma(r)=\tfrac12\left[(\Sigma+p)(e/r)^6+\Sigma-p\right],\qquad
 v^2=\left(r\sigma+\frac{2}{r^3\sigma}\right)^2-1-r^2=:W(r).
$$

At the equilibrium $W(e)=W'(e)=0$ with derivatives here in areal radius. The force derivative $W''(e)/2$ agrees with $s_0^2$. This checks the local linear force. A finite-amplitude oscillation can require a second-order change in the conserved integration data.

## Quadrupole at the second radius

Use the [same interval recurrence](certificate.md) with $e=181/100$. The regular endpoints, matter law and boundary conditions are unchanged. The radial domain of the exterior begins at the new shell. Outward enclosures of the determinant give

| $s$ | $C=0$ | $C=1$ |
|---:|---:|---:|
| 0.2747658731 | (5.692, 5.693) | (3.48, 3.50) × 10⁻¹¹ |
| 0.2747658733 | | (−3.74, −3.73) × 10⁻¹¹ |
| 4 | (−588, −587) | (−4285, −4284) |

The affine sign argument proves a growing quadrupole for **every** $C\in[0,1]$. For $C=1$ one lies in $(0.2747658731,0.2747658733)$. The [induced metric argument](sign.md) forces a nonzero deformation. The [interval check](shear.py) additionally bounds the induced minor between −1.941722 and −1.941716 across this narrow bracket. An independent high-precision series calculation gives $s_2\simeq0.27476587319657$. Combining the two sectors rules out radial oscillations as a sufficient stability test in this model. It leaves open how fast a seed grows on a time-dependent source, and how much growth the physical shell could tolerate.
