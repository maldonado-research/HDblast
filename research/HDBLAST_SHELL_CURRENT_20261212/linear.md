# Matching the weak-field current to vacuum polarization

For a small, spatially uniform electric field, the leading cutoff dependence of the induced Dirac current is proportional to **the time derivative of the field**. Removing that term fixes the zero-frequency normalization. Below the pair threshold of a spatially uniform oscillating source, the remaining response approaches the subtracted one-loop QED answer with a calculable error. For a momentum radius of 32 in the pulse units, the error is below **0.01% of the polarization correction** throughout this frequency range.

This statement concerns the linearized current. The error bound does not transfer to a strong pulse, its first reversal time, the pressure, or the energy of real particles.

## Reference state and sign

Use the [earlier homogeneous Dirac model](https://github.com/maldonado-research/HDblast/blob/afc71edd50af5303f27e38d4ae460b2ab4e78a93/research/HDBLAST_QUANTUM_PULSE_20261212/feedback.md). Write $s=\Omega t_{\rm phys}$, $e=E/E_0$, $a=-qA_z/\Omega$, $a'=e$, $\Omega^2=qE_0$, $\mu=m/\Omega$ and $C=q^2/(2\pi^2)$. The charge magnitude is $q$. The current and work include both spin states.

Let $a_\star$ be a constant reference potential. Write $k$ for the canonical longitudinal label **plus** $a_\star$, $u$ for transverse momentum magnitude, and $b=k+a-a_\star$. Momenta are in units of $\Omega$. Keep the sphere $p^2=k^2+u^2\le\Lambda^2$ with integration measure $dM=u\,du\,dk$. A constant shift of the potential translates the canonical labels oppositely and shifts the reference by the same amount as the potential. Thus $k$ and the set of physical modes at the reference are unchanged. The domain stays fixed in time. A moving kinetic cutoff could exchange energy through its boundary.

Set $\rho^2=\mu^2+u^2$, $\mathbf h=(\rho,0,b)$, $\omega=|\mathbf h|$ and $\omega_0=\sqrt{\mu^2+p^2}$. The finite-band, instantaneous-vacuum-subtracted densities obey
$$
\mathbf R'=2\mathbf h\times\mathbf R,\quad
j=C\int dM\,(R_z+b/\omega),\qquad
r=C\int dM\,(\omega+\mathbf h\cdot\mathbf R),\quad r'=ej .
$$
Project $\mathbf R$ on $\widehat{\mathbf h}$, $(-b,0,\rho)/\omega$ and the Cartesian $y$ direction, naming the components $z,x,y$. The reference vacuum has $(z,x,y)=(-1,0,0)$. At first order about $a=a_\star$, the longitudinal projection remains $z=-1$ and
$$
x'=2\omega_0 y+\rho e/\omega_0^2,\qquad
y'=-2\omega_0x,\qquad
j^{(1)}=C\int dM\,(\rho/\omega_0)x .
$$
The source in $x'$ comes from the changing basis. The component parallel to the Hamiltonian contributes no linear conduction current.

Use a harmonic perturbation proportional to $e^{-i\zeta s}$, with the retarded prescription $\zeta\to\zeta+i0^+$ for switching on from the remote past. From $x''+4\omega_0^2x=\rho e'/\omega_0^2$,
$$
j^{(1)}=K_\Lambda(\zeta)e',\qquad
K_\Lambda(\zeta)=C\int dM\,\frac{\rho^2}{\omega_0^3(4\omega_0^2-\zeta^2)} .
$$
Here and below the frequency multiplier acts on Fourier amplitudes. We linearize before taking the slow limit. A finite-time vacuum initialization can add free oscillations absent from this frequency response.

## Slow term and energy ledger

Putting $v=p/\omega_0$, $V=\Lambda/\sqrt{\Lambda^2+\mu^2}$, angular integration gives
$$
\begin{aligned}
\kappa_\Lambda=K_\Lambda(0)
&=C\int dM\,\frac{\rho^2}{4\omega_0^5}
=\frac C2\int_0^V\frac{v^2(1-v^2/3)}{1-v^2}\,dv\\
&=\frac C3\left[\operatorname{asinh}(\Lambda/\mu)-V+V^3/6\right]\\
&=\frac C3\left[\ln(2\Lambda/\mu)-5/6+O(\mu^2/\Lambda^2)\right].
\end{aligned}
$$
In particular the logarithmic coefficient is $q^2/(6\pi^2)$. For an external driving term $D$ the matched equation is
$$
e'=D-(j-\kappa_\Lambda e'),\qquad
Z e'=D-j,\qquad Z=1-\kappa_\Lambda .
$$
Subtracting $\kappa_\Lambda e'$ from the current requires subtracting $\kappa_\Lambda e^2/2$ from the matter energy if the electromagnetic energy remains $e^2/2$. Equivalently,
$$
\frac{d}{ds}\left(\frac{Z e^2}{2}+r\right)=eD .
$$
These are two ways to write the same subtraction. This identity holds for the finite nonlinear equations too, provided $Z$ is constant and the original $r'=ej$ is preserved. Positivity of the subtracted matter energy does not follow. Removing the species sets both $j$ and $\kappa_\Lambda$ to zero.

## Comparison with the covariant loop

Let $t=\zeta^2/(4\mu^2)$ with real $0\le t<1$. This $t$ is a frequency variable. The drive is $(1+\Pi_\Lambda)e'$ in linear response, where
$$
\Pi_\Lambda=K_\Lambda(\zeta)-\kappa_\Lambda
=\frac{Ct}{2}\int_0^V\frac{v^2(1-v^2/3)}{1-t(1-v^2)}\,dv .
$$
The integrand is positive at nonzero frequency and the correction is real. A harmonic field does zero cycle-averaged work on this linear current below threshold.

The standard zero-momentum-subtracted one-loop result in this sign convention is
$$
\begin{aligned}
\Pi_\infty
&=\frac{q^2\zeta^2}{12\pi^2}\int_{4\mu^2}^\infty
\frac{(1+2\mu^2/\sigma)\sqrt{1-4\mu^2/\sigma}}
{\sigma(\sigma-\zeta^2)}\,d\sigma\\
&=C\int_0^1 dx\,x(1-x)\ln\frac{1}{1-4t x(1-x)} .
\end{aligned}
$$
For the first line see [Aleksandrov, Bokhan, Baksheev and Kudlis, Eqs. (115)–(116)](https://arxiv.org/pdf/2602.00873v1#page=9). Their scalar function $\Pi_R$ has negative absorptive part in that convention. Our correction on the left of Maxwell's equation equals $-\Pi_R(\Omega^2\zeta^2)$ below threshold. Their Eqs. (108)–(110) give the linear current and its local divergence. [Eqs. (141)–(142) and (174)](https://arxiv.org/pdf/2602.00873v1#page=12) discuss the normalization at zero momentum and current–energy consistency with a different regulator.

To verify both representations, substitute $\sigma=4\mu^2/(1-v^2)$ in the dispersion integral. In the logarithmic integral use $v=|2x-1|$ and integrate by parts. Each gives precisely the integral for $\Pi_\Lambda$ with upper endpoint 1. The slow slope is $\Pi_\infty=C\zeta^2/(30\mu^2)+O(t^2)$. At the pair threshold $|\zeta|\Omega=2m$, all quoted values are one-sided limits from smaller frequencies. No above-threshold current is inferred.

## Uniform finite-radius errors

The missing part $\Delta_\Lambda=\Pi_\infty-\Pi_\Lambda$ is exactly the velocity integral over $V<v<1$. Its integrand increases with $t$, so
$$
0\le\Delta_\Lambda\le\frac C2\left[(1-V)-\frac{1-V^3}{9}\right].
$$
The upper endpoint is the threshold limit. The *relative* missing share instead decreases with $t$. Normalize the positive integrand without its prefactor to a probability density on $[0,1]$. The derivative of the probability of $v>V$ is the covariance of its indicator with $(1-v^2)/[1-t(1-v^2)]$. This is nonpositive because the two functions vary in opposite directions, as seen by taking the product of their differences on two independent draws. Evaluating the share at $t\to0$ therefore gives
$$
0\le\frac{\Delta_\Lambda}{\Pi_\infty}
\le 1-\frac{5V^3-V^5}{4}\qquad (0<t<1).
$$

A two-term approximation also has a uniform error. Set $a_c=\mu^2/\Lambda^2$ and $L_c=C\zeta^2/(24\Lambda^2)$. For $\Lambda>0$,
$$
0\le\Delta_\Lambda-L_c[1-(1-t/2)a_c]\le(7/8)L_c\,a_c^2,\qquad
\Delta_\Lambda\le L_c .
$$
Indeed, changing the missing integral back to momentum gives
$$
\Delta_\Lambda=\frac{C\zeta^2}{12}\int_\Lambda^\infty p^{-3}
G_t(\mu^2/p^2)\,dp,\qquad
G_t(x)=\frac{1+3x/2}{(1+x)^{5/2}}\frac{1}{1+(1-t)x}.
$$
Both factors are positive decreasing convex functions of $x\ge0$ (the second may be constant). Each starts at one, with first derivative of magnitude at most one. The first factor has second derivative $(5/4+45x/8)/(1+x)^{9/2}\le5/4$ by the tangent bound on the denominator. The second has second derivative at most two. Hence $0\le G_t''\le21/4$, $G_t'(0)=-(2-t)$ and $G_t(0)=1$. Taylor's inequality followed by integration gives the stated bounds.

## Reference numbers

At $q=0.303$ and $\mu\simeq0.2861189079$, the two error columns round upward. Relative errors are fractions of $\Pi_\infty$.

| $\Lambda$ | $\kappa_\Lambda$ | $Z$ | Absolute error below | Relative error below |
|---:|---:|---:|---:|---:|
| 4 | 0.003875931 | 0.996124069 | $3.957\times10^{-6}$ | 0.006364 |
| 8 | 0.004947594 | 0.995052406 | $9.910\times10^{-7}$ | 0.001597 |
| 12 | 0.005575663 | 0.994424337 | $4.406\times10^{-7}$ | 0.000711 |
| 16 | 0.006021483 | 0.993978517 | $2.479\times10^{-7}$ | 0.000400 |
| 24 | 0.006649964 | 0.993350036 | $1.102\times10^{-7}$ | 0.000178 |
| 32 | 0.007095929 | 0.992904071 | $6.197\times10^{-8}$ | 0.000100 |
| 64 | 0.008170514 | 0.991829486 | $1.550\times10^{-8}$ | 0.000025 |

Run `python -I -B linear.py` beside this file. [The checker](linear.py) uses exact rational upper bounds on the two error columns. It also solves the Cartesian linearized spin equation at 12 test points and compares the radial current, velocity integral and Feynman integral at six frequencies per radius, including the threshold limit. These numerical comparisons check normalization independently of the inequalities.

The continuum agreement applies to the **subtracted linear response at zero spatial momentum**. In particular $Z$ is positive for the listed radii but the logarithm grows without bound at fixed charge. No assertion of an arbitrarily large positive-$Z$ evolution, a fully renormalized nonlinear current or a covariantly renormalized stress tensor follows.
