# Can any tilt work in a neighborhood of the wall?

[Wall inputs](jets.csv) · [Rational check](compatibility.py) · [Derivative comparison](compare_compatibility.py) · [Local stress match](local.md)

**A separately conserved round stiff fluid must pass a local compatibility test.** The two radial derivatives of its velocity are fixed once its rest density and velocity are given. Differentiating in opposite orders gives a quadratic equation for the tilt. On the saved scalar data, the quadratic is strictly positive over the entire interval allowed by nonnegative particle energy on radial null directions. The mismatch occurs even if the fluid is allowed to move relative to the wall.

The test assumes a smooth round five-dimensional gap and a decomposition into a separately conserved perfect fluid with pressure equal to rest density and a traceless remainder obeying the null energy condition. A nonnegative massless particle distribution qualifies. The trace fixes $s=L/3>0$ as a **function throughout the gap**. Fitting only the stress at the wall leaves its transverse derivatives unspecified and does not face this test. All derivatives below are one-sided, excluding the shell source.

## A velocity must have commuting derivatives

Write the fluid stress as $2s\,U_aU_b+s g_{ab}$. Its energy equation gives $\nabla_a(\sqrt{2s}\,U^a)=0$. Its Euler equation says that the exterior derivative of $-\sqrt{2s}\,U^\flat$ has zero contraction with $U$. By round symmetry this two-form has only a time-normal component, so it vanishes. Locally there is a potential

$$
d\psi=-\sqrt{2s}\,U^\flat,\qquad \Box_5\psi=0 .
$$

Use $u=T-h$, $v=T+h$ with $ds^2=-e^{2F}du\,dv+r^2d\Omega_3^2$. Here $h$ increases **outward** toward increasing areal radius. The wall is at $h=0$ with $F=0$ and $T$ proper time. Put $G=\log r$ and write $U=e^{-F}(\cosh\chi\,\partial_T+\sinh\chi\,\partial_h)$. Then

$$
z=\frac{\psi_u}{\psi_v}=e^{2\chi}>0,\qquad
\psi_u\psi_v=e^{2F}s/2,\qquad
\psi_{uv}=-\tfrac32(G_u\psi_v+G_v\psi_u).
$$

For $H=F+\tfrac12\log s+\tfrac32G$, these identities imply

$$
z_u=2H_u z+3G_v z^2,\qquad z_v=-2H_v z-3G_u .
$$

Subtracting the two mixed derivatives and dividing by three requires

$$
\mathcal P(z)=f_+z^2+bz+f_-=0,
\quad f_+=G_{vv}-2H_vG_v,\quad f_-=G_{uu}-2H_uG_u,\quad
b=\tfrac43 H_{uv}-6G_uG_v .
$$

This equation is necessary. Finding a root alone would not prove existence.

## Evaluating the test at the wall

Let $\Phi$ collect the real scalar amplitudes, $V=\dot\Phi$, $N=\partial_h\Phi$ at the wall. Use $k=G_T$, $\sigma=G_h=9/8+\rho$ and $a=F_h=\sigma-3(\rho+p)$, with $\rho,p$ above tension. The total scalar components are $T_{uu}=|V-N|^2/4$ and $T_{vv}=|V+N|^2/4$. Each must be at least its fluid contribution $\psi_u^2$ or $\psi_v^2$. This gives the necessary interval

$$
\frac{2s}{|V+N|^2}\le z\le\frac{|V-N|^2}{2s}.
$$

For canonical massless scalars in the stated Einstein convention the Ricci tensor is $\mathrm{Ric}_{ab}=-4g_{ab}+6Q_{ab}$, where $Q_{ab}=\partial_a\Phi\cdot\partial_b\Phi$ includes the angular gradients. The radial Ricci components obey

$$
\mathrm{Ric}_{vv}=-3(G_{vv}+G_v^2-2F_vG_v),\qquad
\mathrm{Ric}_{uv}=-2F_{uv}-3(G_{uv}+G_uG_v)
$$

and likewise for $uu$. Substitution eliminates the metric second derivatives,

$$
\begin{aligned}
f_\pm&=-(k\pm\sigma)^2-\tfrac12|V\pm N|^2
       -\frac{(k\pm\sigma)(s_T\pm s_h)}{4s},\\
b&=2(\sigma^2-k^2)-\tfrac43-(|V|^2-|N|^2)
       +\tfrac16\left[\frac{4s_{uv}}s-\frac{s_T^2-s_h^2}{s^2}\right].
\end{aligned}
$$

## Computing the mixed derivative without differentiating twice in time

In the following amplitude formulas $\Lambda=\operatorname{diag}(63,63,35,35)$, $D=\Lambda/R^2$, $J=\Phi\cdot D\Phi$ and $s=(|V|^2-|N|^2-J)/2$. Put $W=\sigma N-kV$. The $00,0n,nn$ components of the scalar Hessian in the wall frame are

$$
X=\dot V-aN,\qquad Y=\dot N-aV,\qquad Z=X-3W+D\Phi .
$$

The last identity uses the bulk wave equation. With $V_0=V-k\Phi$ and $N_0=N-\sigma\Phi$,

$$
s_T=V\cdot X-N\cdot Y-V_0\cdot D\Phi,\qquad
s_h=V\cdot Y-N\cdot Z-N_0\cdot D\Phi .
$$

Applying the wave operator to $s=-Q^a{}_a/2$ gives the Bochner identity

$$
4s_{uv}=\mathcal H+\mathrm{Ric}_{ab}Q^{ab}+3(-k s_T+\sigma s_h).
$$

Here $\mathcal H$ denotes the **signed** contraction of both scalar Hessian indices, summed over fields. Its terms are

$$
\begin{aligned}
\mathcal H={}&|X|^2-2|Y|^2+|Z|^2
 +2(N_0\cdot DN_0-V_0\cdot DV_0)\\
 &+\Phi\cdot\Lambda(\Lambda-2I)\Phi/R^4-2W\cdot D\Phi+3|W|^2,\\
\mathrm{Ric}_{ab}Q^{ab}={}&8s+6\left[|V|^4+|N|^4-2(V\cdot N)^2+J^2/3\right].
\end{aligned}
$$

The angular Hessian on each mode is its unit-sphere Hessian divided by $R^2$ plus $W$ times the unit angular metric. The integrated squared unit-sphere Hessian of a normalized harmonic is $\lambda(\lambda-2)$, by integration by parts and $\mathrm{Ric}_{S^3}=2g_{S^3}$. Angular averaging gives the round contraction.

## Result and limits

Run **python3 -IB compatibility.py** beside [jets.csv](jets.csv). The script reads the decimal amplitudes and derivatives as exact fractions. In all 5,732 rows $f_+<0$, so the minimum on the allowed interval is the lesser endpoint value. **Both endpoints exceed 148 in every row.** The smallest value is about 148.992 on Pilot and 148.994 on Mesh, in the normalization above. As a sign and normalization check, a single radial massless scalar with timelike gradient supplies its own conserved stiff fluid. The script verifies exact roots at four such test inputs.

For a derivative check run **python3 -IB compare_compatibility.py PROFILE_FOLDER** with the [replayed profiles](profiles.py), NumPy and SciPy. Computing both time derivatives by cubic splines or by three-point differences gives minima above 148. The largest change of an endpoint minimum between these two estimates is below 0.134 on Pilot and 0.034 on Mesh.

For exact smooth data strict separation from zero persists in a neighborhood by continuity. Thus such data would rule out a smooth decomposition there, even without evolving particle trajectories. The arithmetic verifies the supplied numerical values. It cannot certify the continuum derivatives. Exchange of momentum between sectors, a massive remainder with a different trace, a nonround fluid, or matching only a boundary history requires a different test.
