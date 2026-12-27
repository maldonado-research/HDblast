# Recoil at the first outgoing wave

[Study](README.md) · [Arithmetic](force.py) · [No angular cutoff](tail.md) · [Curvature check](curvature/README.md)

**For a field starting at zero, the angular gradients that reduce normal force take time to build.** Even if the emitter could choose the normal derivative independently of the field velocity, a scalar pulse with the previous angular resolution cannot match the energy and impulse of the ray prescription on every opening interval. This holds on the moving spacetime of the fixed-radius emitter. The proof does not freeze the metric or invoke a short-wavelength approximation.

## Which shell and which force?

Use the [five-dimensional junction](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md) with light speed and anti-de Sitter radius one, $G_{ab}-6g_{ab}=6T_{ab}$, pure anti-de Sitter core and a timelike source at radius $e=1.8$. In a regular untrapped exterior neighborhood write
$$
 ds^2=-N(t,r)^2dt^2+b(t,r)^{-2}dr^2+r^2d\Omega_3^2,\qquad N(t,e)=1 .
$$
Time $t$ is proper age at the source. Use the shell velocity $u$, unit normal $\nu$ pointing to increasing radius, area averages, $J=-T_{u\nu}$ and $P=T_{\nu\nu}$ on the outside. Positive $P$ is a load on the source. Both stress components matter, including for radiation which later returns. Surface density $\Sigma$ and pressure $p_e$ obey
$$
 A=\sqrt{1+e^2},\quad b_e=A-2e\Sigma,\quad g=3A/e-e/A,\quad
 J_0=\Sigma(g-8\Sigma),\quad K=\frac{e}{6b_e},\qquad
 J=-\dot\Sigma,\qquad P=J_0-\frac{\Sigma-p_e}{2K}.
$$
These are the angular and temporal Israel conditions together with the mixed and radial Einstein equations. The area stays fixed, so there is no area work. With stiff material $U$, work store $V$ of pressure $-V$ and isotropic internal radiation $B$ of pressure $B/3$, $V_{\rm eff}=(\Sigma-p_e)/2=V+B/3$. We assume no additional support stresses. No condition at the distant receiving wall enters this local test.

Use the first $0.001$ of the [unsmoothed launch](../HDBLAST_RETURN_PATHS_20261227/launch.md) beginning at $t=0$. Define
$$
 \Sigma_i=\frac{A-\sqrt{A^2-8/e^2}}{2e},\qquad
 w=\sin^2(5\pi t),\quad \xi=\int_0^t w\,dt,\quad
 \Sigma=\frac{g}{8+(g/\Sigma_i-8)\exp(g\xi)},\quad
 J_{\rm tar}=wJ_0 .
$$
Before steering, for uniform energy quantile $x$ the reference massless particles have angle $\theta$ to the normal given by
$$
 f=\frac{1.01J_0}{800(\Sigma/0.10278215)^{5/2}},\quad
 G(x)=x+[x^{1/3}+1-(1-x)^{1/3}]/8,\quad q=\sin^3\theta=10^{-8}+fG(x).
$$
Thus $P_{\rm tar}=(1-d)J_{\rm tar}$ with $d=\int_0^1 (1-\sqrt{1-q^{2/3}})\,dx$. Demand only these moments, allowing the wave to choose a different angular distribution.

Some conservative bounds will suffice. Here $J_0\le g^2/32<1$, so $\Sigma_i-0.001\le\Sigma\le\Sigma_i$, $J_0>0.18$, and the chord bound $\sin(5\pi t)\ge10t$ gives $E_{\rm tar}=\int_0^T J_{\rm tar}\,dt\ge6T^3$. As $\Sigma$ falls, $f$ increases from above 0.00004412. A 100000-cell left sum gives $\int G^{2/3}>0.70236$. Hence
$$
 d\ge\tfrac12 f^{2/3}\int_0^1 G^{2/3}\,dx>d_0=0.000438 .
$$
Also $q^{2/3}<0.002$. Using the denominator $1+\sqrt{1-q^{2/3}}>1.998$ and Jensen's inequality at mean $G=0.625$ gives $d<0.0005$. The [checker](force.py) rounds the roots outwards. Direct quadrature gives $d(0)\simeq0.00043872916$.

## The surface identity

Take real, minimally coupled, free massless scalar fields as the sole exterior stress. Use an orthonormal expansion for the mean over the unit three-sphere. Degree $n-1$ has eigenvalue $\lambda_n=n^2-1$, with $\mu_n=\sqrt{\lambda_n}/e$. Include all field components and copies. A classical ensemble with positive second moments can be incorporated into the inner product. For exact spherical gravity require spherical total stress, for example by equally exciting complete multiplets in distinct fields. A spherical mean alone would give only a mean model. No positivity of vacuum-subtracted quantum stresses is assumed.

At the surface let $\psi$ be the field trace, $v=\partial_t\psi$ and $F=-b\partial_r\psi$. Write $\mu$ for the diagonal operator on the modes. In the orthonormal frame the canonical stress gives
$$
 J=\operatorname{Re}\langle v,F\rangle,\qquad
 2P=|v|^2+|F|^2-|\mu\psi|^2 .
$$
Integrate over $[0,T]$, denoting time-integrated squared norms by double bars, $E=\int J>0$ and $I=\int P$. For any constant $c$,
$$
 \boxed{2(I-cE)=\|F-cv\|^2+(1-c^2)\|v\|^2-\|\mu\psi\|^2.}
$$
This needs finite integrated stresses and the indicated square integrability. It allows inward components, interference and sign changes of $J$. Only the angular term can pay for $I<E$.

Suppose $\psi(0)=0$ and $\psi$ is the time primitive of $v$. Reflect the primitive evenly across $T$ to obtain a function vanishing at 0 and $2T$. The first Dirichlet eigenvalue on that interval yields
$$
 \|\mu\psi\|\le (2T/\pi)\|\mu v\| .
$$
For $n\le M$, $2\mu_M T/\pi\le1$, choose $c=\sqrt{1-(2\mu_M T/\pi)^2}$. Then $I\ge cE$. Equality in this trace inequality is possible with $\psi\propto\sin(\pi t/(2T))$ in the highest mode and $F=cv$. An outgoing solution or a smooth start imposes further conditions. For a nonzero initial trace add $\sqrt{T}|\mu\psi(0)|$ on the right of the primitive inequality. Thus matching the target requires at least
$$
 \sqrt{T}|\mu\psi(0)|\ \ge\
 [\sqrt{d_0(2-d_0)}-2\mu_M T/\pi]_+\,\|v\|.
$$

At zero initial trace, matching $I_{\rm tar},E_{\rm tar}$ at one endpoint requires
$$
 T>\frac{\pi\sqrt{d_0(2-d_0)}}{2\mu_M}.
$$
The monopole alone cannot match at any duration in this launch interval. For $M=1300000$ the lower bound exceeds $6.4365\times10^{-8}$. At $T=5\times10^{-8}$ the fractional deficit $1-I/E$ is below 0.00026429. If energy matches, $I-I_{\rm tar}>0.0001737 E$. This excludes tracking on every prefix. It sets no minimum duration for an arbitrary pulse with a different impulse.

Even with no cutoff, matching on a prefix requires $\|\mu v\|^2/\|v\|^2\ge \pi^2d_0(2-d_0)/(4T^2)$ whenever the numerator is finite. Moreover $2d_0E_{\rm tar}\le\|\mu\psi\|^2$ implies $\|\mu v\|^2/T\ge3\pi^2d_0>0.01296$. Continuity from zero in the angular first-derivative norm is therefore impossible for exact tracking. [The energy test](tail.md) handles even rougher traces under a supply assumption.

## The first effect of spherical spreading

There is also a signed prediction for regular, finitely many modes. Assume initially empty exterior data, no incoming field, smooth coefficients up to the outgoing front on its inner side, bounded derivatives there and a regular expansion $v(t)=a t+O(t^2)$ with $|a|>0$. Let $X=\psi_t/N$, $Z=b\psi_r$ in the bulk. The wave equation gives
$$
 (\partial_t-bN\partial_r)(X+Z)=
 (bN_r+b_t/b)(X+Z)+3bNZ/r-N\lambda_n\psi/r^2 .
$$
Put $b_0=b(0,e)$. For clarity, the first-order Taylor terms in $X,Z$ on the inner side are $a(t-(r-e)/b_0)$ and its negative. Indeed both vanish on the outgoing front $r=e+b_0t+O(t^2)$ by continuous onset, the boundary fixes $X_t=a$, and $Z_t=b_0 X_r$ at the corner. Thus $X+Z=O(t^2)$ and $\psi=O(t^2)$. The past incoming characteristic from $(t,e)$ runs along $r(s)=e+b_0(t-s)+O(t^2)$ to that front at $s=t/2+O(t^2)$. Integrating the equation, only $3bNZ/r$ contributes at order two, giving
$$
 F-v=\frac{3b_0}{2e}\psi+O(t^3),\qquad
 1-\frac{I}{E}=\frac{3T^2}{40}
 \left(\frac{|\mu a|^2}{|a|^2}-\frac{9b_0^2}{4e^2}\right)+O(T^3).
$$
Here $\psi(t,e)=a t^2/2+O(t^3)$ and $E=|a|^2 T^3/3+O(T^4)$. The coefficient follows from the square identity at $c=1$. For this initial mass, $9b_0^2/4$ is between 3 and 8. Pure indices 1 and 2 give **more** impulse than radial particles, index 3 gives less. The result is an asymptotic with fixed modes. The remainder is not uniform as the cutoff grows. A [separate evolution](curvature/README.md) tests the coefficient in the initial static exterior. This calculation assumes regular one-sided solutions, without proving existence for a chosen material controller.

## How much has actually been ruled out?

Hold $J(t)$ fixed. The same initial shell density fixes $\Sigma(t)$ and $K(t)$, so the amount by which the pressure law must change obeys
$$
 \int_0^T \frac{V_{{\rm eff,tar}}-V_{{\rm eff,actual}}}{K}\,dt=I-I_{\rm tar}.
$$
A larger impulse calls for a smaller effective work store. At fixed $B$ this shifts $V$ into $U$. Additional hardware stresses could also change the comparison.

There is a simple exact control experiment. Replace the oblique particles by the [radial null dust solution](../HDBLAST_STATIC_EMITTER_20261218/source.md) with the same $\Sigma(t)$ and exterior mass $m=e^2(1+e^2-b_e^2)$. In outgoing Vaidya time $du=dt/b_e$, $-dm/du=4e^3b_e^2 J$. It has $P=J$, $B=0$, $V=KJ_0(1-w)$, $U=\Sigma-V$, $p_e=\Sigma-2V$. Through the first 0.001 the work store exceeds 0.025, is below $\Sigma/2$ and clears the earlier reserve. The difference from the oblique prescription is just $KJd$, below $1.5\times10^{-17}$ for $t\le5\times10^{-8}$. This exhibits the small absolute scale of the issue. It is a different stress tensor and supplies no scalar or thermal production mechanism. It gives no guarantee of the reserve after the ramp. There is no general obstruction here to transferring energy between the shells.
