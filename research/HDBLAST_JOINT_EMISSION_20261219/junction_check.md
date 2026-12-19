# Local force from the exterior Einstein equations

[Study](README.md) · [Symbolic calculation](junction_check.py) · [Radial source](../HDBLAST_STATIC_EMITTER_20261218/source.md)

A shell held at radius $e$ must support the normal stress of its surroundings. The flux that drains its energy is a separate component of the stress tensor. Both follow directly from the field equations without choosing a radiation model.

Use unit anti-de Sitter length and $G_{ab}-6g_{ab}=6T_{ab}$. In a neighborhood of the exterior face where the areal radius has spacelike gradient, choose local orthogonal time and radius coordinates,
$$
 ds^2=-N(t,r)^2dt^2+b(t,r)^{-2}dr^2+r^2d\Omega_3^2,\qquad N,b>0 .
$$
This allows time dependence, energy transport and anisotropic stress in spherical symmetry. On the stationary layer the unit velocity and normal toward increasing radius are $U=N^{-1}\partial_t$ and $n=b\partial_r$, with proper time $du=N\,dt$. The one-sided exterior Einstein tensor gives
$$
 G^r{}_r=\frac{3b^2}{r}\frac{\partial_r N}{N}+\frac{3(b^2-1)}{r^2},
 \qquad G_{tr}=-\frac{3\partial_t b}{rb}.
$$
Write $b$ for the exterior surface value from here on. The exterior mixed extrinsic curvatures are $K^u{}_{u,+}=b\,\partial_r\log N$ and $K^\theta{}_{\theta,+}=b/e$. In the pure anti-de Sitter core these are $e/A$ and $A/e$, with $A=\sqrt{1+e^2}$. The Israel jumps for total surface density $\Sigma$ and pressure $p_e$ give
$$
 b=A-2e\Sigma,\qquad K^u{}_{u,+}=e/A+6p_e+4\Sigma.
$$
Insert these in the radial and mixed Einstein components. The result on the exterior face is
$$
 \begin{aligned}
 T_{nn}&=\frac{G^r{}_r-6}{6}
 =\frac{3b}{e}p_e-2\Sigma^2-\frac{e}{A}\Sigma,\\
 J&=-T_{ab}U^a n^b=-\frac{b}{6N}G_{tr}
 =\frac{1}{2e}\frac{db}{du}=-\frac{d\Sigma}{du}.
 \end{aligned}
$$
For $p_e=\Sigma-2V$ this implies
$$
 T_{nn}=f(\Sigma)-\frac{6b}{e}V,\qquad
 f(\Sigma)=\Sigma\left(\frac{3A}{e}-\frac{e}{A}-8\Sigma\right).
$$

For a purely outgoing gas of freely streaming massless particles, $T_{nn}/J$ is the energy-flux-weighted mean normal velocity when $J>0$. Fixing the surface state fixes the required $T_{nn}$. A mean normal velocity below one then requires a greater energy current than in the radial realization. This ratio need not apply if other fields, incident flux or extra stresses contribute. The local equations alone do not determine how the radiation propagates or whether the source can supply that current.

Run **python3 -IB junction_check.py** with SymPy (tested with 1.14.0). The program computes the five-dimensional connection and Ricci tensor components from the diagonal metric, checks both exterior equations and substitutes the ordinary Israel jumps. It uses no normal stress jump formula.
