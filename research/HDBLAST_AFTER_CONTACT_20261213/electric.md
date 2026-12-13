# The electric response to a magnetic seed

**With the prescribed logarithmic subtraction, the linear response has a sharp change at a finite but extremely large momentum radius.** Below that radius there is no electric pole in the open right half of the Laplace plane. Above it a growing mode appears, and the prepared state at first contact still excites that mode. This is a diagnostic of this subtraction and preparation. The transition lies far outside the range used for the finite shell bounds.

## 1. Model

Use conformal time $\eta$ and the [local Dirac model and preparation](https://github.com/maldonado-research/HDblast/tree/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_INITIAL_STATE_20261213). Linearize the spinors around the homogeneous constant-mass vacuum with zero electric impulse. Keep the two orthonormal wave profiles and the full causal current at this order. The time-dependent mass of the contracting shell is absent from this reference problem. A simultaneous first-order mass perturbation has zero cross response in the electric current by angular symmetry. Products of mass and electric perturbations are beyond this order. The calculation does not linearize around a finite, already evolving plasma.

For either harmonic $n=3,12$, let $x,y$ be the magnetic and electric coefficients, $d=y'$, $c=c_n=n/(a_0\lambda)$, and $f$ an additional drive. Thus
$$
 x'=c y,\qquad (1-Z_K)d=f-cx-\mathcal J,\qquad
 y(0)=0,\quad x(0)=x_0 .
$$
For the free seed set $f=0$. In a joint small-amplitude expansion $g x$ in the shell equations is second order if the scalar speed and the magnetic seed are both first order. A prescribed scalar drive can also be studied by substituting $f=gx$ in the time-domain equation. The free response alone does not solve that problem.

Use $q=.303$, $.28611<\mu<.28612$, $0<c<5.65\times10^{-9}$, $K\ge R=10^6$, and the same reference momentum one as in the previous study. Write
$$
 \kappa=\frac{q^2}{2\pi^2},\qquad a=\frac\kappa3,\qquad Z_K=a\log K,\qquad
 \omega=\sqrt{r^2+\mu^2},\qquad \Omega_r=2\omega,\qquad M=2\mu .
$$
Here $a$ denotes a charge coefficient, distinct from the initial shell radius $a_0$. The initial occupied subspace is the graph with its first derivative correction and its second derivative correction restricted to $r\ge R$.

## 2. Exact memory at first order

Let $P,N$ project onto the unperturbed positive and negative subspaces. At first order, in the transported basis of the [current calculation](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_INITIAL_STATE_20261213/current.md), the upper off-diagonal block satisfies
$$
 L'+i\Omega_r L=P\Gamma(Y)N/(2\omega),\qquad
 L(0)=\mathbf{1}_{r\ge R}P\Gamma(Y'(0))N/(8\omega^3).
$$
Here $Y$ is the local electric vector with zero fourth component. The first graph term in the electric sector vanishes because $Y(0)=0$. Use $2\operatorname{Re}\operatorname{tr}\Gamma_i L$ and the trace identity
$\operatorname{tr}(\Gamma_iP\Gamma_j N)=2(\delta_{ij}-p_i p_j/\omega^2)$
for spatial components. The angular mean replaces $p_i p_j$ by $r^2\delta_{ij}/3$. Volume projection onto the wave columns gives the identity matrix, leaving one copy of the same memory per harmonic. Define
$$
 W(r)=\frac{\kappa r^2}{2\omega^3}\left(1-\frac{r^2}{3\omega^2}\right).
$$
Solving the block equation and integrating the convolution with $y$ once by parts gives the unmodified current at this order, with $d_0=d(0)$,
$$
 \mathcal J(\eta)=\int_0^K W(r)
 \left[\mathbf{1}_{r\ge R}d_0\cos(\Omega_r\eta)
 +\int_0^\eta\Omega_r\sin(\Omega_r(\eta-v))d(v)\,dv\right]dr .
$$
In particular
$$
 C_K=1-Z_K+\int_R^K W(r)\,dr,\qquad
 C_Kd_0=f(0)-cx_0 .
$$
Changing to $\nu=\Omega_r$ gives $W\,dr=\rho(\nu)d\nu/\nu$ with
$$
 u=\sqrt{1-M^2/\nu^2},\qquad \rho(\nu)=\tfrac a2 u(3-u^2),\qquad
 0\le1-\rho(\nu)/a\le(M/\nu)^4 .
$$
For the last bound rationalize $1-(1+t/2)\sqrt{1-t}$ with $t=M^2/\nu^2$. Thus
$$
 1-a\log R\ \ge C_K\ \ge
 1-a\log R-a M^2/(8R^2)-a M^4/[4(2R)^4]>.978 .
$$
This uses $\log(\Omega_R/(2R))\le M^2/(8R^2)$. The limit $C_\infty$ exists since the integrand difference is integrable and $\Omega_K/K\to2$.

## 3. Transfer function

Use Laplace variable $s$ and $z=s^2$. For finite $K$ with $Z_K\ne1$ the equation for $d$ is a Volterra equation of the second kind with a continuous convolution kernel. For continuously differentiable forcing of exponential order with derivative of exponential order, the unique solution is of exponential order, for example by solving in a sufficiently strongly exponentially weighted supremum norm. Define
$$
 B_L(z)=\int_0^L W(r)\frac{\Omega_r^2}{z+\Omega_r^2}\,dr,\qquad
 D_K(z)=1-Z_K+B_K(z)+c^2/z,\qquad
 H_R(z)=B_R(z)+c^2/z.
$$
Transformation of the memory and $x=x_0+c\int_0^\eta(\eta-v)d(v)\,dv$ gives
$$
 \widehat d(s)=
 \frac{d_0}{s}+\frac{\widehat{f'}(s)-d_0 H_R(z)}{sD_K(z)} .
$$
For constant $f$, including zero, this becomes $\widehat d=d_0T_K(z)/s$ with
$$
 T_K(z)=1-\frac{H_R(z)}{D_K(z)}
 =\frac{1-Z_K+B_K(z)-B_R(z)}{D_K(z)} .
$$
For $K=\infty$ define the symbols by the locally uniform limit away from the negative spectral cut, zero and any poles. In particular
$$
 D_K(z)=C_K+H_R(z)-\int_R^K W(r)\frac{z}{z+\Omega_r^2}\,dr
$$
has a convergent tail of order $O(K^{-2})$ at each fixed such $z$. No separate divergent term $B_\infty$ is needed. A limit of symbols alone does not justify passage to a limit of trajectories.

## 4. Location and onset of the instability

Off the real axis
$$
 \operatorname{Im}D_K(z)=-\operatorname{Im}z
 \left(\frac{c^2}{|z|^2}+\int_0^K
 \frac{W(r)\Omega_r^2}{|z+\Omega_r^2|^2}\,dr\right).
$$
This excludes complex zeros in the $z$ plane. It also excludes any nonreal unstable Laplace pole. For positive $z$ the symbol is strictly decreasing from $+\infty$ to $1-Z_K$ for finite $K$, or to $-\infty$ for infinite radius as shown below. Hence there is a unique positive zero $z=\sigma_K^2$ precisely for
$$
 K>K_*=\exp(1/a),\qquad 1.32992276\times10^{280}<K_*<1.32992277\times10^{280}.
$$
The previous finite shell study used $K\le2.5\times10^{10}$, with $1-Z_K>.96$ under the logarithmic prescription.

For real frequencies $\nu>0$ outside the band, $D_K(-\nu^2)$ increases strictly with $\nu$. There is one simple zero below $M$, since the function tends to $-\infty$ at zero and exceeds $C_K-c^2/M^2>.97$ at the lower band edge from below. For finite $K$ there is a second zero above $\Omega_K$ only when $K<K_*$. Indeed the one-sided limit at $\Omega_K$ from above is $-\infty$, and the limit at infinite frequency is $1-Z_K$. Within the open band the upper boundary value of $D_K$ has imaginary part $-\pi\rho(\nu)/2$ in the $z$ plane, obtained by integrating the simple Cauchy kernel at $\nu$. These are statements on the physical sheet.

**Exactly at $K_*$, a continuous acceleration can fail to exist.** If $d$ is continuous at contact, expand the finite memory through order $\eta^2$. The constant initial term is $d_0\int_R^K W$, and the order-two coefficient is $d_0\int_0^R W\Omega_r^2/2$. The high-frequency part of the convolution cancels the quadratic term from the prepared graph. Since $1-Z_K=0$, a twice differentiable drive must satisfy
$$
 f'(0)=0,\qquad
 f''(0)=\left(c^2+\int_0^R W\Omega_r^2\,dr\right)d_0 .
$$
A constant drive with $d_0\ne0$ fails. The sign also fails if $f=gx$, $x_0\ne0$, $g(0)=g'(0)=0$ and $g''(0)\ge0$, since $d_0=-cx_0/C_K$. These include the derivatives of a prescribed weak-seed scalar drive constructed from the [earlier shell equations](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md). Dropping the quadratic wave work, the contact data $u_{\rm scalar}=\phi=j_{\rm in}=0$ give $g''(0)=2B b_s(0)\dot j_{\rm in}(0)/\lambda^3$ with a nonnegative right-hand incident slope. The spinor mass remains frozen in this drive test.

## 5. Uniform rate and residue bounds

For real $z>0$, integrating the constant part of $\rho/a$ exactly yields
$$
 \frac{D_K(z)}a=\log\frac{2K_*}{\sqrt z}
 +\frac12\log\left(1+\frac{z}{4K^2}\right)+e_K(z),\qquad
 |e_K(z)|<\frac1z .
$$
Terms with $1/K$ are zero at $K=\infty$. The mass-dependent changes in the two logarithms combine to an error at most $M^2/(2z)$. The missing density contributes at most
$\int_M^\infty M^4\,d\nu/(z\nu^3)=M^2/(2z)$.
The last term is $c^2/(az)$, with $M^2+c^2/a<1$.

Write $X=z/(1+z/(4K^2))$. At a positive zero $z=\sigma_K^2$ we have $z>K_*^2$ by evaluating $D_K$ at $K_*^2$, and $X=4K_*^2\exp(2e_K(z))$. Thus
$$
 \left|(1-K_*^2/K^2)\sigma_K^2-4K_*^2\right|
 =z\left|1-\exp(-2e_K(z))\right|<3 .
$$
In particular $\sigma_K>2.6598\times10^{280}$, and $|X-4K_*^2|<3$. The positive root decreases to $\sigma_\infty$ as $K$ grows, since $\partial_K D_K(z)<0$ for $z>0$ by $W(K)<a/K$, and the symbol converges at fixed positive $z$.

For the derivative, compare the integral in $-2z^2 D_K'(z)/a$ with the unit-density integral over $0<\nu<2K$,
$$
 2z^2\int_0^{2K}\frac{\nu}{(\nu^2+z)^2}d\nu=X .
$$
Removing $0<\nu<M$, extending $2K$ to $\Omega_K$ and charging the density difference cost at most $M^2$ each. Including $2c^2/a$ gives total error below one. At the zero, therefore,
$$
 \left|-2z^2 D_K'(z)/a-4K_*^2\right|<4,\qquad
 \left|z H_R(z)/a-2R^2\right|<1 .
$$
For the second inequality start with $\int_M^{\Omega_R}\nu\,d\nu=2R^2$. The two losses are bounded by $M^2/2$ and $\Omega_R^4/(4z)$ respectively for the density and the factor $z/(z+\nu^2)$. Their sum is below one. The addition $c^2/a$ is also below one.

It follows that for every $K>K_*$ including infinite radius, the normalized step response has positive Laplace residue
$$
 A_K=\operatorname{Res}_{s=\sigma_K}\frac{T_K(s^2)}s
 =-\frac{H_R(z)}{2z D_K'(z)},\qquad
 2.82\times10^{-549}< A_K <2.84\times10^{-549}.
$$
This is the coefficient of the growing exponential, half the coefficient of the corresponding hyperbolic cosine. For a prescribed nonconstant drive the pole is excited unless
$\widehat{f'}(\sigma_K)=d_0 H_R(\sigma_K^2)$,
provided the forcing transform is analytic there. A pulse supported strictly after contact can change this equality while leaving all initial derivatives untouched. A smooth nonnegative pulse of compact support, for instance, has $\widehat{f'}(\sigma_K)=\sigma_K\widehat f(\sigma_K)>0$ if it is nonzero. An initial prescription using only contact data cannot enforce this cancellation for every possible future drive.

The [checker](electric.py) verifies the numerical margins using rational arithmetic, Machin's formula for $\pi$, a positive exponential series with outward rounding and successive squarings. It also verifies $A_K\exp(1264)>2.5$, $A_K\exp(1300)>10^{16}+1$ and $\sigma_K\eta>1264$ for $\eta\ge4.76\times10^{-278}$. These numbers refer to the mathematical linear response in the adopted dimensionless units. They supply no physical prediction at these extreme frequencies.
