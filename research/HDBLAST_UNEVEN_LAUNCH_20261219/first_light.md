# What a perfectly absorbing receiver must see at first light

[Overview](README.md) · [Timing model](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) · [Clock and transfer checks](first_light.py)

This is a **conditional boundary test** at first reception, separate from [the two triangles](evolution.md) feeding the emitter. Suppose the leading front extends smoothly without a caustic to the round, initially unperturbed outer wall. Keep the spherical vacuum ahead, common connection on the front, regular one-sided traces, identical angular patterns on the two copies and perfect absorption. Use $a_1$ for the catch radius and $\tau$ for receiver proper time since reception along geodesics in its induced metric orthogonal to the first cut. Use $\mathscr R$ for newly deposited radiation density. The tilt below is relative to this geodesic frame. We derive necessary initial coefficients for a continuation, without constructing it.

## How much angular contrast survives?

Normalize the leading affine ray $k$ to unit energy at the source. With $f(r)=1+r^2-8/r^2$ and $b=\sqrt{f(e)}$, its conserved Killing energy evaluated from the vacuum side is $b$. The affine tangent is common across the front and the angular area element scales as $r^3$. Its frequency ratio in the receiving frame is
$$
 \chi=-k\cdot U_{\rm rec}
 =\frac{b}{\sqrt{f(a_1)}}\,\gamma(1-v)
 =\frac{b}{a_1(B+H_1)},\qquad
 H_1=\sqrt{B^2-f(a_1)/a_1^2},\quad B=9/8 .
$$
Indeed $\gamma=a_1B/\sqrt{f(a_1)}$ and $v=H_1/B$ relative to the static vacuum frame. These factors are uniform on the round cut. For an initially fixed source density the luminosity per face is $\Sigma_0[j_0+\epsilon F_1(0)Y]$. The dust transport equation dilutes this by $(e/a_1)^3$. Both projections in $-T_{Un}$ supply $\chi$, and the two faces double the transfer. With zero earlier radiation, the initial dilution term vanishes. Hence
$$
 \boxed{\partial_\tau\mathscr R(0^+,\Omega)
 =2\Sigma_0(e/a_1)^3\chi^2
 [j_0+\epsilon F_1(0)Y(\Omega)]+O(\epsilon^2).}
$$
The fractional angular variation of the initial deposition rate equals that of the emitted power. A uniform redshift reduces the absolute rate. The angular mean has no first-order correction for this harmonic. Different patterns on the two sides would instead enter through the sum of their fluxes. Antisymmetric perturbations could cancel.

At $e=1.8$ the [common-slice clock](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) gives $a_1=2.4667481301\ldots$. Then $\chi\simeq0.31953$, $j_0\simeq0.93908$ and the initial slope is about $0.01507483+0.01605276\,\epsilon F_1(0)Y$. These are model units. The spherical slope can also be obtained from the [Vaidya mass balance](../HDBLAST_SHELL_TIMING_20261218/timing.md) with power $-\mu_{,u_{\rm Vaidya}}=4e^3 b^2\Sigma_0j_0$. The program checks both calculations.

## Avoid dividing by zero radiation density

Assume the absorbed component immediately has perfect-fluid pressure $\mathscr R/3$, no anisotropic stress, a regular velocity limit, and the incident null congruence stays orthogonal to surfaces of constant launch label $u$. The fixed tension contributes no tangential divergence. Use local Gaussian proper time and angles on the wall. Let $s(\Omega)=\partial_\tau\mathscr R(0^+,\Omega)>0$ and let $V_i$ be the **covariant angular velocity component** of the fluid. The newly formed component has momentum density $4\mathscr R V_i/3$ at linear order.

On the first cut the incident flux carries zero tangential momentum. Conservation forces $s V_i(0^+)=0$, so the limiting tilt is zero. Also $u|_{\rm rec}=\chi\tau+O(\tau^2)$ with constant $\chi$, since $-du=k^\flat$ on the front in the unit-emission normalization. Therefore $T_{ni}=O(\tau^2)$ on the wall under smooth one-sided evolution. In the momentum equation, expansion multiplying $\mathscr R V_i$ contributes only at that order. The first nonzero balance is
$$
 \frac43\partial_\tau(\mathscr R V_i)+\frac13\partial_i\mathscr R
 =O(\tau^2),\qquad
 \boxed{V_i=-\frac{\tau}{8}\partial_i\log s+O(\tau^2).}
$$
The linear slope is approximately $-0.133109\,\epsilon F_1(0)\partial_iY$. A regular fluid initially moves toward lower deposition. The factor eight includes the growth of the inertia as energy arrives. Dividing the Euler equation by the vanishing density at the first cut would obscure this term.

These formulas supply tests for a moving receiver calculation. Immediate isotropic pressure is an imposed constitutive law. An unthermalized stream with a different stress tensor can fail the velocity test even if it deposits exactly the same energy. Neither coefficient predicts a cosmic sky map.
