# Growing modes of a static shell in five-dimensional anti-de Sitter space

[Overview](README.md) · [Interval proof](certificate.md) · [Local gravity](local.md) · [Radiation](flux.md)

**Question.** Can gravity on both sides of the shell and the global boundary conditions remove the growing branch inferred from a short-wave calculation? For the following nonradiating reference configuration the answer is no, even at angular degree two. This is a linear result for an ideal surface. Turning off emission changes the pressure needed for equilibrium. The calculation therefore compares two distinct solutions.

## Background and material

In units of the AdS radius let

$$
 ds^2=dx^2-N^2dt^2+r^2d\Omega_3^2,\quad
 f=1+r^2-\mu/r^2,\quad r'=\sqrt f,\quad N=\sqrt{f(r)/f(e)}.
$$

The shell radius is $e=9/5$. The core has $\mu_-=0$, the exterior $\mu_+=8$. Each side uses its own radial proper distance $x$ increasing outwards. The time coordinate restricts to shell proper time. Both sides are vacuum with $R_{AB}=-4g_{AB}$. The exterior starts outside its formal horizon and extends to the AdS boundary. There is no receiving shell. Use a prime for $d/dx$ and brackets for exterior minus interior. The background mixed extrinsic curvature has time and spatial eigenvalues

$$
 a=N'/N=\frac{r+\mu/r^3}{\sqrt f},\quad c=r'/r,\quad
 \Delta=a-c,\quad
 a'=1-3\mu/r^4-a^2,\quad c'=c\Delta,\quad ac+c^2=2+r^{-2}.
$$

With $K_{ab}=\partial_x g_{ab}/2$ on the background, the Israel convention is
$[K^a{}_b]=-6(S^a{}_b-\delta^a_b\,\mathrm{tr}(S)/3)$. Thus for an isotropic layer,

$$
 \Sigma=-[c]/2,\qquad p=([a]+2[c])/6,\qquad
 w=\frac p\Sigma=\frac{e^2/A+A-D}{3D},\qquad
 A=\sqrt{1+e^2},\quad D=\sqrt{1+e^2-8/e^2}.
$$

Here $\Sigma\simeq0.20232995$ and $w\simeq0.57658997$. Specify the linear material response $\delta p=C\delta\Sigma$ with $0\le C\le1$, no shear stress and no bending rigidity. For a local perfect fluid $C$ is the squared sound speed. A local linear law through this equilibrium can have slope one even though $p/\Sigma<1$. The radiating example in [the surface study](../HDBLAST_EMITTER_RESPONSE_20261218/layer.md) instead requires $p=\Sigma$ along its orbit.

## Vacuum perturbations

Use a scalar harmonic $Y=\exp(st)Y_\ell$ with $-\nabla^2_\Omega Y_\ell=L Y_\ell$, $L=\ell(\ell+2)$, $\ell\ge2$, $s>0$. Tensor and vector sectors decouple. In scalar longitudinal (Regge–Wheeler) gauge set both orbit–sphere cross terms and the scalar trace-free angular perturbation to zero. The latter fixes the angular gauge scalar and the former fix the two orbit components. Suppressing $Y$, write

$$
 h_{tt}=-2N^2\phi,\quad h_{xx}=2\alpha,\quad h_{xt}=b,\quad h_{ij}=2\psi g_{ij}.
$$

Let $K=L/r^2$ denote the squared angular wave number, $S=s^2/N^2$ and $R=S/K$. With the radial lapse $n=1+\alpha Y$ and shift covector $\beta_t=bY$, the time and angular mixed curvature variations at fixed radius are

$$
 U=\phi'-a\alpha+sb/N^2,\qquad V=\psi'-c\alpha .
$$

The off-diagonal components are $\delta K^t{}_i=b\,\partial_iY/(2N^2)$ and $\delta K^i{}_t=-b\,\nabla_\Omega^i Y/(2r^2)$. To derive the radial equations one may use the induced metric $\gamma$ on each timelike slice and its covariant derivative $D_a$. The mixed tangential Ricci equation is

$$
 R^a{}_b[5]=R^a{}_b[\gamma]
 -n^{-1}(\partial_x-\mathcal L_\beta)K^a{}_b
 -\mathrm{tr}(K)K^a{}_b-n^{-1}D^aD_b n .
$$

Here $\mathrm{tr}(K)$ means the trace of the curvature tensor. The trace-free spatial equation gives $\alpha=-\phi-\psi$. The two Codazzi constraints $D_a K^a{}_b=D_b\mathrm{tr}(K)$ yield

$$
 b=\frac{6s}{K}(V-\Delta\psi),\qquad
 U=3R(V-\Delta\psi)-2V-\Delta\phi .
$$

The Gauss constraint $R[\gamma]=-12+\mathrm{tr}(K)^2-\mathrm{tr}(K^2)$ gives

$$
 6S\psi+2K\phi+4(K-3/r^2)\psi=6cU+6(a+2c)V .
$$

Eliminating $U$ gives

$$
 (K+3c\Delta)\phi=3(a+3cR)V-(9cR\Delta+3S+2K-6/r^2)\psi.
$$

Use the spatial trace and the definition of $V$ to propagate

$$
 \psi'=V+c\alpha,\qquad
 V'=\alpha c'+(S+K-4/r^2)\psi-(a+6c)V-cU .
$$

For an overdetermination check, substitution and differentiation recover the remaining equations

$$
 \begin{aligned}
 \phi'&=U+a\alpha-sb/N^2,\\
 b'&=2s(2\psi+\alpha)-(a+c)b,\\
 U'&=\alpha a'+K\phi+3S\psi+S\alpha-(2a+3c)U-3aV .
 \end{aligned}
$$

[Symbolic checks](identities.py) verify the elimination and the identities within this system. They start with the projected equations.

## Two-dimensional propagation and the endpoints

Define $X=r\sqrt f V$, $j=\mu/r^2$, $g=2j-1$, $C_0=L+3g$, $H=(r^2+j)/f$, $P=s^2 f(e)/L$. Then $R=Pr^2/f$ and

$$
 \phi=3(H+3R)X/C_0-(2+3R-12j/C_0)\psi .
$$

Putting $Z_0=(\psi,X)^\mathsf{T}$ gives $dZ_0/d\log r=MZ_0$ with

$$
 M=\begin{pmatrix}
 1+3R-12j/C_0 & 1/f-3(H+3R)/C_0\\
 L(1+R)-4+(3R-1)g & -3(1+R)
 \end{pmatrix}.
$$

In [enclose.py](enclose.py) the variables named g and j stand for $j$ and $g$ respectively. Both $f$ and $C_0\ge L-3$ are positive throughout the two propagation regions. Taking the eigenvectors of the limiting matrices selects one solution per side.

* At the center the powers of $r$ are $\ell,-\ell-2$. Choose $\psi\sim (r/e)^\ell$, $X/\psi\to\ell-1$. Then $\phi/\psi\to-2$, $\alpha/\psi\to1$ and $b=O(r^{\ell+1})$. The radial and angular spatial factors agree to leading order, giving regular Cartesian data.
* At infinity the powers are $0,-2$. The constant branch has $\phi/\psi\to-1$ and deforms the boundary metric. Fix the conformal boundary metric by taking $\psi\sim(e/r)^2$ and $X/\psi\to(L-3)(1+P)/(1+3P)$. This gives $\phi/\psi\to1$, $\alpha/\psi\to-2$. In the convention $h\mapsto h+\mathcal L_\zeta g$ the common leading tangential factor can be removed with $\zeta^x=-\psi+O(r^{-4})$. Tangential shifts of order $r^{-4}$ cancel the radial cross terms to leading order, leaving relative tangential variations of order $r^{-4}$.

Both selected Frobenius series use the larger power in their own outward-from-endpoint small variable. Their positive-order recurrence matrices are invertible. Their data depend continuously on $s$ for positive $s$. Regular continuation to the shell preserves this continuity.

## The perturbed junctions

In the fixed bulk gauges, permit independent proper normal displacements $\xi_\pm Y$. The trace-free angular and time–angle parts of induced metric matching first enforce common tangential shifts, which a surface reparametrization removes. The remaining first-form conditions are $[\phi+a\xi]=[\psi+c\xi]=0$ with each product evaluated on its own face. The correction to mixed curvature from the graph is

$$
 (K^a{}_b)'\xi Y-D^aD_b(\xi Y).
$$

For an isotropic fluid the angular trace-free Israel jump vanishes. Since the trace-free Hessian harmonic is nonzero, this gives $[\xi]=0$. The common Hessian now drops out of every jump. The scalar conditions become

$$
 \delta\Sigma=-[V+c'\xi]/2,\qquad
 [U+a'\xi]+(2+3C)[V+c'\xi]=0 .
$$

The time–angle jump determines the scalar velocity because $\Sigma+p>0$. The other mixed component follows by symmetry after lowering with the common induced metric. Subtracting the vacuum Codazzi and Gauss constraints gives intrinsic conservation and the normal force equation respectively. Imposing another independent force condition would overcount the system.

For each side propagate the selected column to $r=e$. Use $G=2+3C$. The exact mode condition is the vanishing of

$$
 \mathcal D(s,C)=\det\begin{pmatrix}
 \phi_+&-\phi_-&[a]\\
 \psi_+&-\psi_-&[c]\\
 U_++G V_+&-U_--G V_-&[a']+G[c']
 \end{pmatrix}.
$$

The unknowns are the two column amplitudes and common displacement. There is no division by a fitted shell amplitude. A nonzero null vector excites a bulk field since $[c]\ne0$, and the scalar gauge is fixed for $\ell\ge2$. The [interval check](certificate.md) additionally proves nonzero displacement and invariant spatial shear for the tightly bracketed mode at $C=1$.

## Numerical comparisons

At degree two the [cutoff solver](shoot.py) finds the following positive rates in inverse AdS units of shell proper time. It brackets one root per row. This table does not count other roots.

| Slope $C$ | $s$ |
|---:|---:|
| 0 | 3.75784798 |
| 1/3 | 3.05804822 |
| $w$ | 2.43037102 |
| 1 | 0.62073569 |

Growth per unit time is distinct from a signal propagation speed. For $C=1$ compare two numerical procedures. The first propagates from log-radius cutoffs $\log(r/e)=\pm6,\pm10$ with DOP853 and brackets the determinant zero. A scalar shift of the matrix controls amplitude without changing its direction. The second uses [high-precision endpoint series](independent.py) in different radial variables, solves the first two rows at unit displacement and zeros the last mismatch. Its variable named X is a different combination defined in its shell function.

| $\ell$ | $s$ | $s/k_\ell$ | $s-k_\ell\sqrt w$ |
|---:|---:|---:|---:|
| 2 | 0.620736 | 0.395034 | −0.572444 |
| 3 | 1.146597 | 0.532890 | −0.487232 |
| 4 | 1.621836 | 0.595901 | −0.444812 |
| 6 | 2.518694 | 0.654376 | −0.403988 |
| 10 | 4.246977 | 0.697850 | −0.374189 |
| 20 | 8.494947 | 0.728965 | −0.353914 |
| 40 | 16.946606 | 0.744219 | −0.344217 |
| 80 | 33.828079 | 0.751792 | −0.339402 |
| 160 | 67.580017 | 0.755568 | −0.336990 |
| 320 | 135.078342 | 0.757452 | −0.335781 |

Here $k_\ell=\sqrt{L}/e$. Keeping only the [local gravitational correction](local.md) to the bend suggests $s-k_\ell\sqrt w\to-\Sigma\sqrt{(1+w)/w}=-0.33456924\ldots$ by expanding $\Sigma s^2-pk_\ell^2+2\Sigma^2\sqrt{s^2+k_\ell^2}=0$. The numerical trend is consistent with this estimate. It does not prove an asymptotic theorem. Finite thickness, anisotropic stresses and the response of a second wall can change the problem. Neither solver treats a discharging background.
