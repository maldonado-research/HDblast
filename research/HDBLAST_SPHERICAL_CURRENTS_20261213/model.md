# A vector current on the receiving sphere

## Scope and units

HDblast asks if a higher-dimensional event could have supplied the energy for a hot universe. This calculation starts on the receiving shell at first contact with one of two prescribed incident histories. The shell is still contracting. Its reflection changes with the local state. The signal from the emitter is fixed. There is no inferred initial temperature or observational fit.

We use the [previous shell equations and normalization](https://github.com/maldonado-research/HDblast/blob/5e2f8630bd461d0a4b8b9d49819288fdff3fe8fc/research/HDBLAST_TWO_WAVES_20261213/model.md) and the [archived inputs](previous/inputs.zip). In natural units let $L=50$ micrometres, $M_4=2.435\times10^{18}$ GeV, $\epsilon=2\times10^{-25}$, $q=.303$, $E_0=\sqrt{6\epsilon}M_4/L$ and $\Omega_0=\sqrt{qE_0}$. The trial charged species has mass .511 MeV, so $\mu=m/\Omega_0\simeq .286119$. Shell density is measured in $6M_4^2/L^2$ and physical electric strength in $E_0$.

A dot denotes differentiation with respect to proper time from contact in units of $L$, denoted $t$. Use $s=\lambda t$ with $\lambda=L\Omega_0\simeq452540941.06$, radius ratio $\alpha=a/a_0$ and **primes with respect to** $d\eta=ds/\alpha$. The scalar velocity is $u=\dot\phi$. The scalar coupling is $B=5.201356182053545\times10^9$. Let $c_n=n/(a_0\lambda)$, $g=B\alpha u/\lambda$.

## Two smooth spatial profiles

On the unit three-sphere in complex coordinates, put $\theta=z_1 dz_2-z_2 dz_1$. We use the orthonormal frame and orientation of the [spherical construction](https://github.com/maldonado-research/HDblast/blob/5e2f8630bd461d0a4b8b9d49819288fdff3fe8fc/research/HDBLAST_TWO_WAVES_20261213/spatial.md). Take
$$
 V_{12}=\sqrt{11}\operatorname{Re}(z_1^{10}\theta),\qquad
 V_3=\sqrt2\operatorname{Re}(z_i\theta).
$$
Index $i=1$ gives coincident maxima and $i=2$ gives disjoint maxima. Interchanging coordinates in the earlier disjoint example gives this convention up to signs absorbed by uniform phases. These are orthogonal unit-volume-RMS curl eigenfields. At $t_h=|z_1|^2$ the short magnitude is $\beta=\sqrt{11}t_h^5$. The long magnitude is $l=\sqrt{2d}$, with $d=t_h$ or $1-t_h$. In local axes write
$$
 P=(V_3,V_{12}),\quad
 V_{12}=(\beta,0),\quad V_3=l(\cos\chi,\sin\chi).
$$
The relative phase $\chi$ is uniform independently of the uniform volume variable $t_h\in[0,1]$. Reflection in the short axis halves the angular range for the local calculations. We use Gauss–Legendre volume nodes and equally weighted midpoint angles on $[0,\pi]$. The matrix of inner products $\langle P^\top P\rangle$ is checked against the identity. The fields start purely magnetic, with $x_3=\sqrt{(1-f)10^{-35}}$, $x_{12}=\sqrt{f10^{-35}}$, $f=.001$. Both electric coefficients vanish, total magnetic density is $10^{-60}$, and the initial particle population is empty.

## Fields, births and work

At each position the local comoving electric vector is $Y=Py$ and the observed field is $Y/\alpha^2$. The projected system is
$$
 x_n'=c_n y_n,\qquad y_n'=(g-c_n)x_n-\mathcal J_n,\qquad
 \mathcal J=\langle P^\top j\rangle,\qquad A'=y .
$$
The local impulse accumulated since birth at $b$ is $P[A(\eta)-A(b)]$. Cold cohorts start with zero kinetic momentum. Put $F=|Y|$ and use the local constant electric field approximation for the number of **both charges**,
$$
 dC=\frac{q^2}{2\pi^3} F_b^2 \exp(-\pi\mu^2\alpha_b^2/F_b)\,d\eta_b .
$$
The source vanishes at zero field. The default model counts crossings as fresh throughout. It retains existing particles even if the field turns. This ignores blocking and coherent interference. For the width test, multiply by $e^{-z}dz\,d\varphi/(2\pi)$ and add initial momentum perpendicular to $Y_b$ of magnitude $\sqrt{F_b z/\pi}$ with transverse azimuth $\varphi$. Paired offsets have zero mean. Gauss–Laguerre nodes integrate $z$. The azimuth integral uses midpoint angles on $[0,\pi]$ by reflection across the field plane. Components normal to this plane enter the energy but give zero mean current there. The control with a fixed axis needs only the magnitude of the transverse momentum.

If $p$ is the resulting momentum with the charge sign absorbed and $\omega=\sqrt{\mu^2\alpha^2+|p|^2}$, write
$$
 D=\left\langle\int \omega\,dC\right\rangle,\quad
 M=\left\langle\int \frac{\mu^2\alpha}{\omega}\,dC\right\rangle,\quad
 j=\int \frac p\omega\,dC+\frac{Y}{F^2}\frac{d}{d\eta}\int\omega_b\,dC.
$$
The final term is zero at $F=0$. It pays the birth cost along the instantaneous field. The identity $\langle Y\cdot j\rangle=y\cdot\mathcal J$ fixes the transpose in the projection. With $W_n=(x_n^2+y_n^2)/2$, scalar work $R_n$ and modal work $K_n$,
$$
 R_n'=g x_n y_n,\qquad K_n'=y_n\mathcal J_n,\qquad
 W_n-W_n(0)=R_n-K_n,\qquad D=\sum K_n+\int M\,d\alpha .
$$
Negative $K_3$ is cumulative gain of the long wave from the current. A single local reversal is no longer a unique event. We use common clocks across geometries. The long coefficient's zero does not imply a zero in the local vector.

## Shell evolution

Let $r=\epsilon(D+\sum W_n)/\alpha^4$, $\mathcal T=\epsilon\alpha M/\alpha^4$, $G=\epsilon B x\cdot y/\alpha^4$, $v=\phi/.0012$, $V=.01272v^2(3-2v)$ and $e=V+u^2/2+r$. Write $b_s=95[(10^6\phi)^2+.01]^{-.1}/[1+(10^6\phi/69)^2]$. For the linearly interpolated incident amplitude $j_{\rm in}$ set $F_{\rm in}=j_{\rm in}^2$, $P_r=(j_{\rm in}-b_su)^2$. The [coupled calculation](waves.cpp) uses the archived contact state including the gap mass $m_g$, and evolves
$$
\begin{aligned}
 \dot a&=aH,\quad \dot\phi=u,\quad
 \dot u=2b_sj_{\rm in}-(b_s^2+3H)u-V_\phi-G,\\
 \dot H&=a^{-2}-2m_g/a^4-(1+e)(3u^2+4r-\mathcal T)-F_{\rm in}-P_r,\\
 \dot m_g&=-2a^4[(1+e+H)F_{\rm in}-(1+e-H)P_r].
\end{aligned}
$$
The field correction to the background is below binary64 resolution here. The [density and speed proof](excursion.md) addresses this scale separation without using the simulated current history.

## Time step and diagnostics

Each step uses two classical RK4 half steps around a common implicit kinetic midpoint at fixed intermediate radius. As in the earlier calculation the small particle energy and mass derivative in the gravitational terms are held at incoming values through both half steps. The local potential advances by $dY$ at midpoint vector $Y$ over $d=\Delta s/\alpha$. For old particles the discrete velocity is $(p_i+p_f)/(\omega_i+\omega_f)$. A cohort born halfway through the impulse costs its full final energy, including half the acceleration. Thus kinetic work is the exact change of particle energy at fixed mass, up to solver tolerance. The birth-only integral records just $\omega_b$. We drop intervals of total local number below $10^{-35}$ by default. The midpoint iteration stops at maximum component change below $8\times10^{-16}$.

The [survey driver](survey.py) reports cubic spline extrema of the comoving short coefficient. Currents and current residuals in a row describe the interval just ended. The projected current at the long zero uses its midpoint time. States at comparison times use the spline, including rows at exact nodes. The residual fraction near the first crest uses spline interpolation of the recorded squared-current diagnostics. Its half-step time offset and finite quadrature are tested under refinement. With $Q=I-PP^*$ denoting the orthogonal complement in the spatial field space, the stored residual is $\|Qj\|_2^2=\langle|j|^2\rangle-|\mathcal J|^2$. The rejected impulse is $\|\int Qj\,d\eta\|_2^2$. Neither is an energy fraction.

The check columns measure total wave and matter balance scaled by $1+D+\sum W_n$, particle balance by $1+D$, projection error by one plus absolute integrated particle work, and each wave's error by $1+W_n+|R_n|+|K_n|$. Orthogonality error uses $10^{-22}+\langle|j|^2\rangle$. Shell checks use absolute errors in $H^2+a^{-2}=e(2+e)+m_g/a^4$, the integral of $\dot e=F_{\rm in}-P_r-H(3u^2+4r-\mathcal T)$, and the scalar impulse identity obtained by integrating $\alpha^3(\dot u+3Hu)$ and substituting the magnetic equations. A gradient slot has $x=0$ and no magnetic term. The 14-only addition or the gradient-only addition to harmonic 12 uses the slot labeled 3 in the generic two-slot output. Their initial harmonic 12 amplitude is the reduced one, and the extra slot starts empty.

Production is local in these trajectories. [Transport estimates](paths.md), [independent local work](local.md) and [Dirac mode tests](rotation.md) assess specific approximations. They do not replace a coupled, renormalized current or a field solver enforcing local charge conservation.
