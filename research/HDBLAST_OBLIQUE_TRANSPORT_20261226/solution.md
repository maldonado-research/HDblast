# From emission directions to a moving receiver

[Overview](README.md) · [Geometry](geometry.md) · [Integrate in emitter time](transport.py) · [Independent polar solution](polar.md) · [Interval bounds](bounds.md)

## What is held fixed

The bulk has four spatial dimensions, spherical symmetry and unit anti-de Sitter (AdS) radius. Use $G_{ab}-6g_{ab}=6T_{ab}$. Two identical bulk regions end on one expanding, perfectly absorbing three-sphere. Each contains a vacuum core and a stationary material layer at $e=9/5$. Initially the receiver is at radius 2 and the intervening vacuum has mass parameter 8 per side. There is initially no radiation in flight. Use the [common static vacuum slice](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md). A radial photon reaches the wall at inverse radius $z_0\simeq0.40539201703575862$. Set receiver time $t=0$ there. The wall starts with zero absorbed radiation, effective tension $\lambda=9/8$ and the expanding sign. The receiver's material obeys $p=R/3$ for the added radiation. This is an assumed constitutive relation.

Let $s$ be emitter proper time since launch, $C(s)$ the outward direction cosine and $J$ the outgoing local energy current per unit area. Populate all tangential orientations equally on that cone. Define
$$
 A=\sqrt{1+e^2},\quad b=A-2e\Sigma,\quad
 \mu=e^2(A^2-b^2),\quad
 g=3A/e-e/A,\quad J_0(\Sigma)=\Sigma(g-8\Sigma).
$$
The [stationary junction](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md) requires
$$
 \Sigma'=-J,\qquad \mu'=-4e^3bJ,\qquad
 p_e=\Sigma-\frac{e}{3b}(J_0-CJ).
$$
Here $\Sigma,p_e$ are total surface density and pressure. In particular the normal stress is $CJ$. To compare on equal emitted energy at every source age, choose $J=J_0$. Then
$$
 \Sigma(s)=\frac{g}{8+(g/\Sigma_0-8)\exp(gs)},\qquad
 \Sigma_0=\frac{A-\sqrt{1+e^2-8/e^2}}{2e}.
$$
This fixes the entire source mass history even as the pressure changes. The code calls constant $C=1-\delta$ with this law **power**. For **pulse**, take $C=1-\delta h(s)$ with
$$
 h(s)=\begin{cases}
 \sin^4\!\big(\pi(s-0.52)/0.16\big)&0.52<s<0.60,\\
 1&0.60\le s\le0.635,\\
 \sin^4\!\big(\pi(0.697-s)/0.124\big)&0.635<s<0.697,\\
 0&\text{otherwise}.
 \end{cases}
$$
The direction angle is continuously differentiable. The source stays radial until after a radial round trip. We prescribe a local schedule, with no assumption that a return signal causes it. This schedule was chosen to test a degeneracy, so the resulting fit has no status as a blind prediction. In **force**, keep $C$ constant and choose $J=J_0/C$ so that $p_e=\Sigma$. Replace $s$ by $s/C$ in the density formula. This fixes the normal stress law at each state, changing the time history of emission.

## Transport without freezing the metric

The [single-cone geometry](geometry.md) solves the bulk field equations along outgoing ray labels. The mass parameter and Kodama energy stay constant along each projected ray by [a rank-one property of the stress](variation.md). Define
$$
 L=\frac{e^2(1-C^2)}{b^2},\quad
 L'=\frac{L\mu'/e^2-2e^2CC'}{b^2},\quad
 F(x)=1+x^2-\mu x^4,\quad c(x)=\sqrt{1-LF(x)}.
$$
At wall radius $a=1/z$, define $S=\lambda+Yz^4$ with $Y=a^4R$ and $H=\sqrt{S^2-F(z)}$. The map from source to receiver uses the metric coefficient
$$
 B=\frac1b+\frac12\int_z^{1/e}\frac{L'-\mu'L^2 x^4}{c(x)^3}\,dx .
$$
In particular an angle that changes with time affects the interval **between** arrivals. Replacing $B$ by $1/b$ discards this effect. With $c=c(z)$ the wall sees incidence cosine $c_w=(Sc-H)/(S-Hc)$ and local energy ratio $\omega=bz(S-Hc)/F(z)$. Invert the wall velocity in the emission coordinates and count the absorbed energy on both faces to obtain
$$
 t'=\frac{B F(z)}{z(S-H/c)},\qquad
 z'=-Hz\,t',\qquad
 Y'=\frac{2e^3J\omega}{z}=-\frac{\mu'}{2(S+Hc_w)}.
$$
The final equality checks the moving mass law including normal force. In the radial limit $B=1/b$, $t'=(S+H)/(bz)$, $c_w=1$. At the angular joins the metric, its radial derivatives and the particle stresses are continuous. At the two plateau edges the second derivative of the prescribed cosine can jump. The time derivative of B can then jump in this chart. The curvature uses radial derivatives of B and mixed first derivatives, with no distributional second time derivative of B. The induced metric and the tangential extrinsic curvature on either side agree. At the leading edge the mass is continuous. In a chart adapted to that edge one can extend $\mu=8$ and the initial $L$ into the vacuum, with the same induced metric. The particle current runs tangent to the front. A sharp turn-on idealizes a step in stress. The steered and radial histories share exactly this radial front.

For constant tilt account for the leading delay in vacuum. Let $H_0(x)=\sqrt{\lambda^2-F(x)}$ with $\mu=8$ and use the initial $L$ in $c(x)$. The first reception $z_f$ solves
$$
 \int_{z_f}^{z_0}\frac{dx}{H_0(\lambda+H_0)}
 =\int_{z_f}^{1/e}\frac{L\,dx}{c(1+c)},\qquad
 t_f=\int_{z_f}^{z_0}\frac{dx}{xH_0}.
$$
The terms are the receiver's additional retarded time and the ray's angular delay. The gap is strictly increasing as $z_f$ decreases when $c\lambda>H_0$. The code checks a crossing, then starts the illuminated equations at $(t_f,z_f,0)$. A first-light clock shifts both exposure ends forward by $t_f$.

## Regularity and energy

Positive $B$, $c$ and $Sc-H$ keep the emission labels ordered, outward and incident. The [uniform estimates](steer.md) bound $bB>0.19$, $c>0.87$ and $H/S<0.61$ for all tested schedules. For example, the possible decrease of $bB$ below 1 is bounded by $(2JL+eC\max(C',0)/b)/0.87^3$ by dropping the positive mass-loss term in the integral and using the expression for $L'$. This controls the part of the pulse when newer rays straighten and catch up. The bounds close using $0\le Y\le32/9$ from the mass law. On any finite wall time interval $H$ is bounded and $z$ stays positive. The regular equations in wall time therefore depend continuously on the steering amplitude. None of these statements ensures that every late outgoing ray ever meets the wall.

Define the incident flux $Q=2J_U=z^4Y'/t'$ on the receiver. The exposure and energy integrals use different weights,
$$
 M=\int_{s_1}^{s_2} z^4Y'\,ds,\qquad
 \mathcal H=\int_0^{s_2} zY'\,ds,\qquad
 \mathcal W=\int_0^{s_2} H zY t'\,ds,\qquad
 E(t_2)=z(t_2)Y(t_2)=\mathcal H-\mathcal W .
$$
Here $t(s_i)=t_i$ and $t_2-t_1=1$. Heat means incoming local energy summed on the expanding area per unit solid angle. It gives no thermalization criterion. Emitted proper energy, gravitational mass parameter, received heat and stored energy are distinct. The model absorbs all incident rays. Radiation still in flight has yet to be counted.

| Through closing, per unit solid angle | Radial | Matched steering, numerical |
|---|---:|---:|
| Incoming energy $\mathcal H$ | 0.31296575 | 0.31279552 |
| Expansion work $\mathcal W$ | 0.25556863 | 0.25538250 |
| Stored energy $E$ | 0.05739712 | 0.05741303 |

The decrease in work exceeds the decrease in incoming energy. A mean flux gain in a chosen time window can therefore coexist with lower total delivery and a small increase in the energy retained.
