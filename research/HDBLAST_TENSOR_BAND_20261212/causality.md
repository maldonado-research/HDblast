# Could one event at launch organize the imposed pattern?

Only over a small patch in this geometry. The source law in the [tensor calculation](../HDBLAST_TENSOR_ECHO_20261212/source.md) assigns a directional pattern to material across an entire three-sphere. The internal wave switches on at donor time $s_*\simeq0.00554181$. We ask how far one localized disturbance on the donor at launch could send information by that time. The following bound allows paths through the fifth dimension, including paths through the receiving shell to the other side.

## Assumptions

* Work on the unperturbed spherical background. The donor clock $s$ labels outgoing rays and agrees at the common receiver under mirror symmetry. The areal radius $r$ is continuous, and the spherical identifications use the same angles, up to a fixed isometry. No other identifications or prior angular correlations are assumed in the single-seed test.
* In each smooth region, including the pure anti-de Sitter interiors, use the [radial chart](../HDBLAST_TENSOR_ECHO_20261212/radial/)

$$
d\ell^2=-\frac{f}{C^2}ds^2-\frac{2}{C}ds\,dr+r^2d\Omega_3^2 .
$$

* Throughout the relevant patch assume $C\ge c>0$ and $f\le K$. Let $R_0$ be the launch radius and $R_*$ the radius of either donor at $s_*$. Require $R_0-Ks_*/(2c)>0$. The bound applies to propagation causal with respect to this five-dimensional metric.

## Bound for any causal route

A future causal trajectory parametrized by $\lambda$ has $s'\ge0$ on each sheet. Its angular speed $|\theta'|$ in the unit sphere metric satisfies

$$
\sqrt C\,r|\theta'|\le\sqrt{s'}\sqrt{2r'+(f/C)s'} .
$$

Where $s'=0$ a future null segment has $r'\ge0$ and no angular motion. Everywhere $r'\ge -Ks'/(2c)$. Consequently the entire path stays at

$$
r\ge r_{\min}=R_0-\frac{Ks_*}{2c}>0.
$$

This also excludes passage through either center. Gradients can change at a shell, but $s$ and $r$ are continuous. Integrate along the path and use Cauchy–Schwarz. The radial contributions telescope even for repeated crossings. For a path ending on either donor at $s_*$,

$$
\boxed{
d_{S^3}(\theta_0,\theta_*)\le\int|\theta'|\,d\lambda
\le \frac{\sqrt{s_*[Ks_*/c+2(R_*-R_0)]/c}}{R_0-Ks_*/(2c)}
}.
$$

This is a bound on where new information can arrive. It does not rely on a particular angular harmonic.

## Applying it to this launch

Take $s_*\le0.005542$, $R_0\ge4.69529$, $R_*\le4.69590$, $K=23.1$ and $c=4$. These imply $r_{\min}\ge4.679287475$ and angular reach below **0.00146 radians**, about 0.084 degrees on the source three-sphere. This is not an angle on the observed sky.

[cone.py](cone.py) checks the squared inequality using rational numbers. It also checks the proposed inputs against [sampled histories](cone.json) at 2,048, 4,096 and 8,192 steps. Both material laws and reflection signs have the same background up to onset, when the channel energy is still zero. The channel length can differ but it does no work on an empty channel. One representative trajectory suffices.

In the gap, the [radial constraints](../HDBLAST_RETURN_FEEDBACK_20261212/donor.md) give nondecreasing mass outward on a regular outgoing cut and $C_r/C=-\mu_r/(r^2 f)$. There is positive donor mass and nonnegative returning flux. Thus $f\le 1+a^2$ and the minimum gap $C$ occurs at the receiver. Before the returning stream, the unilluminated part of a cut has $C=B_+$, the donor value. In the interior $C=\beta_i+v\ge B_+$ and $f=1+r^2$. The sampled maximum of $1+a^2$ is below 23.091. The sampled minimum of $C$ through a small buffer beyond onset exceeds 4.079. The interpolated onset radius is 4.69583949. **These are numerical checks of the assumptions. We have no enclosure between samples.**

For scale, a cap of radius $\chi$ covers a fraction

$$
\frac{4\pi\int_0^\chi\sin^2 u\,du}{2\pi^2}
\le\frac{2\chi^3}{3\pi}
$$

of the three-sphere. The bound is below $6.61\times10^{-10}$ here. Even 1.5 billion such launch cones could not cover one whole donor by onset. This last statement concerns coverage by point events restricted to launch on the donors. It is not a count of particles or a requirement that the model contain that many sources.

A pattern may already be present in the initial data. An earlier common cause, spatially distributed preparation or an event in the interior with a different causal history is outside this bound. A localized stress can also have a nonzero projection onto a global harmonic. The bound limits preparation of the **full imposed pattern** from a single donor launch point. It does not rule out a local source of tensor waves.
