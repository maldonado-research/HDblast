# The emitter's normal equation from the core

[Surface law](../HDBLAST_EMITTER_RESPONSE_20261218/layer.md) · [Outgoing radiation](../HDBLAST_SHELL_RIPPLES_20261218/flux.md) · [Vacuum perturbations](../HDBLAST_SHELL_RIPPLES_20261218/vacuum.md) · [Symbolic checks](core.py)

The stiff surface law gives a geometric condition on the **inner face** of the emitter. The condition holds for a bent surface and permits gravitational waves in the vacuum core. Its linearization gives a forced equation for each scalar harmonic. The unknown core field is part of that forcing.

## Exact cancellation

Use the same outward unit normal $n$ from core to exterior on both faces, $K_{ab}=e_a^M e_b^N\nabla_M n_N$, $[K]=K^+-K^-$ and the arithmetic mean $\langle K\rangle$. Let $\gamma$ be the induced metric, $U$ the unit fluid velocity and $P^{ab}=\gamma^{ab}+U^aU^b$ the spatial projector. With total pressure $p=\Sigma>0$ and no shear stress,
$$
 Q^{ab}=U^aU^b+P^{ab},\qquad S^{ab}=\Sigma Q^{ab},\qquad
 \gamma_{ab}Q^{ab}=2,\quad Q^{ab}Q_{ab}=4 .
$$
The two sides have the same cosmological constant. The core is vacuum and the exterior stress at the layer is $J(U+n)\otimes(U+n)$, so $[T_{nn}]=J$. The [Israel and normal equations](../HDBLAST_SHELL_RIPPLES_20261218/local.md) at $\kappa_5^2=6$ give
$$
 [K_{ab}]=-6\Sigma(Q_{ab}-2\gamma_{ab}/3),\qquad
 \Sigma Q^{ab}\langle K_{ab}\rangle=J .
$$
Thus $Q^{ab}[K_{ab}]=-16\Sigma$. For the specified local law $J=\Sigma(g-8\Sigma+F)$ it follows that
$$
 \boxed{\mathcal K^-\equiv K^-_{UU}+P^{ab}K^-_{ab}
 =J/\Sigma+8\Sigma=g+F .}
$$
Here $g$ is the constant denoted $g_*$ in the [exterior construction](extension.md), and $F$ is the change in emissivity per density from the response channels. In the marker model $F=\sum_j h_j(z_j-1/2)$. The cancellation uses the pressure **measured on the moving surface**. An incident stream, altered emission direction or additional material stress can change it. This relation follows from the normal Einstein constraints and the jump, so one must count it only once.

## Displacement on the stationary trajectory

Use unit AdS length and the unperturbed core metric
$$
 G=dx^2-N^2dt^2+r^2d\Omega_3^2,\qquad r'=\sqrt{1+r^2},
 \quad r(0)=e,\quad A=\sqrt{1+e^2},\quad N=r'/A .
$$
A prime is $\partial_x$. The background emitter stays at $x=0$ with $t$ its proper time, $F=0$ and evolving $\Sigma$. The time and angular eigenvalues of the mixed curvature are $a=N'/N$ and $c=r'/r$. At the surface,
$$
 a=e/A,\qquad c=A/e,\qquad
 -a+3c=\frac{3+2e^2}{eA}=g,\qquad
 W=a'-3c'=\frac{1}{A^2}+\frac{3}{e^2}.
$$
The lapse $N$ here is distinct from the marker density. Since $K^-_{Ui}=0$ on this background, a first-order change of tangential fluid velocity has zero contribution to $\delta\mathcal K^-$. Normalization of $U$ is included by taking the negative of the mixed time component plus the spatial trace.

Write the perturbed surface in core coordinates as a proper normal graph $x=\xi(t,\Omega)$ to first order. For fixed bulk metric the change of the mixed curvature is
$$
 \delta K^a{}_b=\xi(K^a{}_b)'-D^a D_b\xi ,
$$
with $D$ the induced background derivative. This follows by varying the unit normal covector from $dx$ to $dx-d\xi$ and evaluating at the shifted radius. The contribution to $\delta\mathcal K^-$ is $-(\partial_t^2+\Delta_\Omega/e^2+W)\xi$.

For the core metric perturbation $h$, use scalar longitudinal gauge. Suppress the harmonic $Y_\ell$, where $-\Delta_\Omega Y_\ell=L Y_\ell$, $L=\ell(\ell+2)$. The only metric components are
$$
 h_{tt}=-2N^2\phi,\qquad h_{xx}=2\alpha,\qquad h_{xt}=b,\qquad
 h_{ij}=2\psi G_{ij}.
$$
At fixed $x$ the radial lapse is $1+\alpha$ and the shift covector has time component $b$. In $K_{ab}$ the shift contributes $-D_{(a}h_{b)x}$. Raising an index with the perturbed metric gives the mixed time and spatial diagonal changes
$$
 \mathcal U=\phi'-a\alpha+\partial_t b/N^2,\qquad V=\psi'-c\alpha .
$$
Combining the two variations at $x=0$ gives the equation for the harmonic coefficients,
$$
 \boxed{\ddot\xi_\ell+\left(W-\frac{L}{e^2}\right)\xi_\ell
 =\left.(-\mathcal U+3V)\right|_{0^-}-\delta F_\ell .}
$$
Dots here are $\partial_t$. No separation in time is needed. For $\ell=0$ in an unchanged AdS chart the areal shift is $q=A\xi_0$, recovering $\ddot q+W q=-A\delta F_0$. For $\ell\ge2$ the coefficient $W-L/e^2$ is negative. Growth in the homogeneous displacement equation alone does not establish a growing solution of the coupled problem.

For $\ell\ge2$ the vacuum Codazzi equations give another way to evaluate the metric term. At the surface, putting $\Delta=a-c$ and $k^2=L/e^2$,
$$
 \mathcal U=\tfrac12\dot b-2V-\Delta\phi,\qquad
 k^2 b=6\partial_t(V-\Delta\psi),\qquad
 -\mathcal U+3V=5V+\Delta\phi-\tfrac12\dot b .
$$
For a separated core field proportional to $\exp(st)$ this reduces to $(5-3s^2/k^2)V+\Delta(\phi+3s^2\psi/k^2)$. The [regular vacuum branch](../HDBLAST_SHELL_RIPPLES_20261218/vacuum.md) behaves as $\psi=O(r^\ell)$ at the center. Regularity permits a nonzero contribution at the emitter. Matching, bulk initial data and the surface response are still needed to determine the right-hand side.

The material spatial trace provides another useful variable. Its perturbation $\kappa_\ell=\delta(P^{ab}K^-_{ab})_\ell$ includes both the metric change and the graph. Since $c'=-1/e^2$ at the surface, setting $D_\ell=k^2-3/e^2$ gives
$$
 \kappa_\ell=3V+D_\ell\xi_\ell,\qquad
 (\partial_t^2+W-k^2)\kappa_\ell=
 -D_\ell\delta F_\ell-D_\ell\mathcal U+3(\partial_t^2+A^{-2})V .
$$
The background spatial trace is constant, so $\kappa_\ell$ is invariant under coordinate changes. In the material frame notation, $\lambda=k^2$, $\chi=c$, $\alpha_0=-a$, $d=c-a$, $D=D_\ell$ and $\Omega^2=W$. The metric term is $-\mathcal W$ with
$$
 \mathcal W=D_\ell\mathcal U-3(\partial_t^2+A^{-2})V
           =-2D_\ell(V+d\psi).
$$
The second equality follows by substituting the two Codazzi equations and the vacuum Gauss equation $3\ddot\psi+k^2\phi+2D_\ell\psi=3c\mathcal U+3(a+2c)V$. Here $V$ denotes a metric derivative. The exterior construction uses $V$ for a surface velocity potential.

## Gauge check

In a general perturbation of the same background the fixed-surface metric contribution is
$$
 \mathcal T[h]=Q_0^{ab}\left(\tfrac12\nabla_x h_{ab}-D_a h_{xb}\right)
                 -\tfrac12 g h_{xx}\quad\text{at }x=0 .
$$
Here $Q_0$ is the background $Q$. The first derivative is the bulk covariant derivative projected on the surface. The second acts on the intrinsic one-form with components $h_{xb}$. In fact the lapse gives the last term, the shift gives $-Q_0^{ab}D_a h_{xb}$, and the change of the inverse induced metric converts $\partial_x h_{ab}$ into $\nabla_x h_{ab}$ under the contraction. In longitudinal gauge $\mathcal T=-\mathcal U+3V$.

Under $h\mapsto h-\mathcal L_\zeta G$ the graph changes by $+\zeta^x$ at the surface. Substitution gives
$$
 \mathcal T[-\mathcal L_\zeta G]=(\partial_t^2+\Delta_\Omega/e^2+W)\zeta^x .
$$
This cancels the change of the graph contribution. The background $F=0$ is constant as well. The scalar equation is invariant under changes of bulk and surface coordinates.

For $\ell\ge2$ vanishing scalar trace-free angular metric perturbation fixes the angular gauge scalar, and vanishing orbit–angle components fix the remaining two bulk scalar shifts. The spatial trace-free curvature in the material frame vanishes in the background. Its perturbation in this gauge on the core face is
$$
 \delta(K^-_{ij})^{\rm TF}=-\xi_\ell (D_iD_j Y_\ell)^{\rm TF}.
$$
This is a physical shear diagnostic. The Hessian's trace-free part is nonzero for these harmonics. For $\ell=0,1$ it vanishes and the longitudinal conditions leave residual freedom. The graph equation still applies in a chosen chart, with the metric term transformed along with the graph.

Run `python3 -I -B core.py` with SymPy. The [check](core.py) builds the curvature directly from the displaced embedding and coordinate Christoffel symbols with arbitrary first derivatives of the metric perturbation. It tests the contraction, pure gauge cancellation and longitudinal forcing, then differentiates the exact radial acceleration law independently.
