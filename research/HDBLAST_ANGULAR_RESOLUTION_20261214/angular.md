# Two scalar waves determine the two tensor polarizations

On a round shell the [calibrated tensor source](../HDBLAST_FIRST_SIGNAL_20261214/signal.md) has an exact reduction to two rotationally symmetric scalar responses. The reduction applies to an evolving radius. It also gives a diagnostic for a numerical simulation. **Every nonzero finite angular truncation with the weights used here drives both receiver locations from the initial instant.** Thus a nonzero early sample at finite angular resolution cannot by itself locate the gravitational front.

## Conventions and result

Let $\tau$ be proper time from onset on the shell, $a(\tau)$ its radius and $\chi$ the angular distance from the source $o$ along a great circle. The angular delta $\delta_\Omega$ has unit integral on the **unit** three-sphere. Its proper-volume counterpart is $\delta_\Omega/a(\tau)^3$. Take $E_1$ along the great circle with $E_2,E_3$ parallel transported, oriented $123$. Work in an orthonormal frame with

$$
P=(E_2\otimes E_2-E_3\otimes E_3)/\sqrt2,\qquad
X=(E_2\otimes E_3+E_3\otimes E_2)/\sqrt2 .
$$

Write $H_+=P:H$ and $H_\times=X:H$ for projections of the angular tensor perturbation. Its metric convention is $\delta g_{ij}=2r^2 H_{ij}$ in unit-sphere coordinates.

On each physical spatial slice use the symmetrized curl $K$ and the metric linearization $C$ of the Cotton–York tensor,

$$
(Kh)_{ij}=\epsilon_{(i}{}^{kl}\nabla_k h_{j)l},\qquad
C h=\delta_h\big[\epsilon_i{}^{kl}\nabla_k(\mathrm{Ric}_{lj}-R\gamma_{lj}/4)\big].
$$

Here $\gamma$ is the physical round metric, $R$ its scalar curvature and the parentheses denote the average over the two index orders. The prescribed mixed angular stress, with one index raised after differentiation, is

$$
S=P\,\delta_\Omega/a^3,\qquad
\Pi=Q_s\big(f_6 C S+f_7 K C S\big).
$$

$Q_s$ is a common small amplitude. Near onset $f_m(\tau)=\tau_+^m/m!$. The angular reduction allows arbitrary temporal envelopes, including the later cutoff in [waves.py](waves.py).

Let $\mathcal L_\ell[j]$ denote the [retarded radial response](waves.md) on the shell to stress coefficient $j$. The inward derivative is $-3j$ and the factor 3 is included in $\mathcal L_\ell$. Put $n=\ell+1$. In the absence of bulk tensor driving the homogeneous radial operator is

$$
\Box_2+\frac{3}{r}Dr\cdot D-\frac{n^2-1}{r^2}.
$$

It is the same operator for both signs of tensor curl and for an ordinary scalar harmonic of the same degree. Use that scalar operator also at $\ell=0,1$. Define two scalar boundary traces with a common angular cutoff $N$ and real degree weights $w_\ell$,

$$
F_m(t,\chi)=
\sum_{\ell=0}^N w_\ell\,
\frac{n\sin(n\chi)}{2\pi^2\sin\chi}
\mathcal L_\ell[f_m/a^m](t),\qquad m=6,7 .
$$

Here $t$ denotes the sample time. The unfiltered scalar drives are $(f_m/a^m)\delta_\Omega$. The angular factor is the scalar addition kernel. The regular zonal solution is proportional to $\sin(n\chi)/\sin\chi$ and its value at coincidence is the multiplicity $n^2$ divided by the unit volume $2\pi^2$.

**Exact formula.** At fixed $t$ let $x=\cos\chi$ and $V_m=(1-x^2)^2\partial_x^2 F_m$. Here $x$ is local angular notation. The evolution calculation uses a separate conformal clock. For $0<\chi<\pi$,

$$
\boxed{\displaystyle
H_+=\frac{Q_s}{2}\big(\partial_x^2 V_7-2\partial_x^2 F_7\big),\qquad
H_\times=\frac{Q_s}{2\sqrt{1-x^2}}\,\partial_x V_6 .}
$$

Both expressions remove the two lowest scalar degrees, proportional to $1$ and $x$. Equivalently, with $D_\chi=\partial_\chi$ and $c=\cot\chi$, write $H_+=Q_s O_+ F_7/2$ and $H_\times=Q_s O_\times F_6/2$ where

$$
\begin{aligned}
O_+ &=D_\chi^4+2cD_\chi^3-(3c^2+2)D_\chi^2+c(3c^2+5)D_\chi,\\
O_\times &=-D_\chi^3-cD_\chi^2+(c^2-1)D_\chi .
\end{aligned}
$$

These identities are exact at finite $N$. They pass to distributional limits on the open angular interval whenever the relevant series converge there as distributions. Differentiation is local, so the reduction itself preserves angular support. A cutoff applied to the source or trace is a different operation. The [finite-time correction](correction.md) uses the unfiltered local formula under additional smoothness assumptions.

## 1. Curl and the spatial delta

Write $\kappa=a^{-2}$ and let $h$ be a transverse traceless (TT) tensor. On the round three-sphere integration by parts gives $K^\ast=K$. The one-index curl of a TT tensor is symmetric since its antisymmetric part contracts to the divergence and the gradient of the trace. Commuting two covariant derivatives in a second curl gives

$$
K^2 h=(-\nabla^2+3\kappa)h .
$$

This convention agrees with [Pitrou and Pereira, Eqs. III.3–III.5](https://arxiv.org/html/1909.13687#S3.E5). The TT Ricci variation is $\delta_h\mathrm{Ric}=-\nabla^2h/2+3\kappa h$ and $\delta_h R=0$. The Schouten variation subtracts $3\kappa h/2$ from the Ricci variation. Varying the covariant derivative of the background Schouten tensor $\kappa\gamma/2$ subtracts the derivative of a further $\kappa h/2$ by metric compatibility. Thus

$$
C h=\tfrac12 K(-\nabla^2+2\kappa)h
    =\tfrac12 K(K^2-\kappa)h .
$$

The linearized Cotton–York tensor is TT because its nonlinear counterpart is trace free and divergence free and vanishes on the round sphere. Its linearization annihilates infinitesimal coordinate changes and conformal variations, since those keep the metric conformally flat. The orthogonal complement of TT consists of trace and symmetrized-gradient terms by the usual decomposition of symmetric tensors on a closed sphere. Consequently the displayed self-adjoint polynomial in $K$ suffices when testing $C S$ against a TT harmonic, even for the point seed $S$. One can first smooth the seed and then take the distributional limit.

Let $T_{\ell\sigma j}$ be unit-sphere orthonormal TT harmonics with $\ell\ge2$, curl sign $\sigma=\pm1$ and degeneracy index $j$. In physical orthonormal components their curl eigenvalues are $\sigma n/a$. The number per sign is $d_\ell=n^2-4$. Indeed the TT rough Laplacian has eigenvalue $-(n^2-3)/a^2$ and the two signs have equal multiplicity by reflection. See the [tensor equations](../HDBLAST_TENSOR_ECHO_20261212/equations.md). Testing the source against these harmonics with unit angular measure gives

$$
\Pi_{\ell\sigma j}=
Q_s\,\frac{n(n^2-1)}{2a^6}
\left(\sigma f_6+\frac{n}{a}f_7\right)
\big(T_{\ell\sigma j}^\ast(o):P\big).
$$

Three inverse powers of $a$ come from the proper spatial delta. The other powers come from the operators. If the scalar retarded kernel is instead integrated against proper boundary volume, its measure supplies $a(\tau)^3\,d\tau\,d\Omega$ in the convolution.

## 2. Angular projection and its sign

Define real functions $C_\ell,S_\ell$ by

$$
C_\ell+i S_\ell=
\sum_{k=0}^{\ell-2}
\frac{\binom{\ell+2-k}{4}}{\binom{\ell+3}{5}}\,
e^{i(\ell-2k)\chi}.
$$

The parallel-frame projection of the helicity addition kernel applied to the seed is

$$
\sum_j T_{\ell\sigma j}(\chi)
\big(T_{\ell\sigma j}^\ast(o):P\big)
=\frac{d_\ell}{10\pi^2}
\big(C_\ell P-\sigma S_\ell X\big).
$$

Here are details of the weights and orientation. Use $S^3=SU(2)$ with the action $q\mapsto l q r^{-1}$ and the diagonal subgroup fixing the identity. Take imaginary quaternion axes with $[E_1,E_2]=2E_3$. The spin-two fiber is the five-dimensional space of symmetric traceless tensors. Under $SU(2)_L\times SU(2)_R$ the two TT representations are $(j_0+2,j_0)$ and its swap, where $j_0=(\ell-2)/2$. The diagonal spins run from 2 to $\ell$, so no spin-one divergence can occur. The rough Laplacian on the unit sphere has negative eigenvalue with magnitude $2(C_L+C_R)-6=\ell(\ell+2)-2$, using spin Casimirs $C_i=j_i(j_i+1)$. Each representation has dimension $(2j_0+5)(2j_0+1)=d_\ell$. These two representations exhaust the TT multiplicity.

The radial projector is the diagonal-spin-two matrix element of the inverse group action in the parallel frame. Its normalization at coincidence is fixed by isotropy to $d_\ell/(5\,\mathrm{Vol}(S^3))$. This is the spin-two specialization of [David, Gaberdiel and Gopakumar, Eq. 3.65](https://arxiv.org/html/0911.5085#S3.E65) with the two representation orders kept separate. Their [Eq. C.193](https://arxiv.org/html/0911.5085#A3.E193) gives the squared Clebsch–Gordan coefficients.

Explicitly the lift $(\exp(\chi E_1/2),\exp(-\chi E_1/2))$ sends the origin to the ray and transports the frame parallel along it. The circular vector $(P+iX)/\sqrt2$ has diagonal magnetic number 2. In the first representation its spin-two highest weight has coefficients $c_k$ in the product states with magnetic numbers $(j_0+2-k,-j_0+k)$. Annihilation by the diagonal raising operator gives

$$
\frac{c_{k+1}}{c_k}=-\sqrt{\frac{2j_0-k}{2j_0+4-k}} .
$$

Normalizing the squared coefficients gives exactly the binomial weights above. The inverse lift contributes the phase $e^{i(\ell-2k)\chi}$ and exchanging the representations conjugates the phase.

To fix the curl sign, let $A_i$ act by the rotation $E_i\times$ on both tensor indices, so $A_1 P=2X$. The projection of the difference of the two spin generators onto diagonal spin 2 is $(C_L-C_R)/6=n/3$ times the diagonal generator. This follows by taking its scalar product with the sum of the generators. The inverse lift therefore differentiates the first normalized projector at the origin as $-(n/3) A_i$. Contracting the symmetrized curl with $-A_i$ gives $3$ times the identity on trace-free tensors. The first representation has curl $+n$ on the unit sphere. Taking the real linear polarization then gives $C_\ell P-S_\ell X$. Useful checks are $C_\ell(0)=1$, $S_\ell'(0)=2n/3$ and $C_2+iS_2=e^{2i\chi}$.

## 3. From the harmonic sum to the local formula

Set $p_n=(n^2-4)n(n^2-1)$. Summing both curl signs cancels the unwanted cross terms. At one degree, before multiplication by $w_\ell$, the result is

$$
\begin{aligned}
H_{+,\ell} &= \frac{Q_s}{10\pi^2}\,n p_n C_\ell\,\mathcal L_\ell[f_7/a^7],\\
H_{\times,\ell} &=-\frac{Q_s}{10\pi^2}\,p_n S_\ell\,\mathcal L_\ell[f_6/a^6].
\end{aligned}
$$

These are the sums in the numerical implementation. To prove the local formula, let $U_\ell(x)=\sin(n\chi)/\sin\chi$ and use a formal variable $z$. The ordinary generating function for $U_\ell$ and the binomial sum above give

$$
\begin{aligned}
G &=\sum_{\ell\ge0} n U_\ell(x) z^\ell
 =\frac{1-z^2}{(1-2xz+z^2)^2},\\
J &=\sum_{\ell\ge2}p_n(C_\ell+iS_\ell) z^\ell
 =\frac{120z^2 e^{2i\chi}}
 {(1-ze^{-i\chi})(1-ze^{i\chi})^5}.
\end{aligned}
$$

In the second line $p_n=120\binom{\ell+3}{5}$ cancels the normalization. Apply the two operators in $x$ to $G$. Using $e^{i\chi}=x+i\sqrt{1-x^2}$ and real $z$ gives

$$
O_+G=\tfrac25(1+z\partial_z)\operatorname{Re}J,\qquad
O_\times G=-\tfrac25\operatorname{Im}J .
$$

For direct verification the intermediate function is $(1-x^2)^2\partial_x^2G=24z^2(1-z^2)(1-x^2)^2/(1-2xz+z^2)^4$. Comparing coefficients and restoring $1/(2\pi^2)$ in the scalar addition kernel proves the boxed identities degree by degree. The radial evolution may depend on time because no angular derivative acts on it.

## 4. A finite sum gives an immediate response at both locations

Take a nonzero finite collection of real algebraic weights on degrees $2\le\ell\le N$, equal for both curl signs. This includes the sharp cutoff and the polynomial taper used in the calculation. Put

$$
A_N(\chi)=\sum_{\ell=2}^N w_\ell n p_n C_\ell(\chi),\qquad
B_N(\chi)=\sum_{\ell=2}^N w_\ell p_n S_\ell(\chi).
$$

Both functions are nonzero at either of the chosen angles $1/47$ and $5/47$ radians. To see this, write each as a Laurent polynomial in $e^{i\chi}$ with algebraic coefficients. The largest active degree contributes a nonzero highest positive frequency through its $k=0$ term, with no opposite endpoint term of the same magnitude. All lower degrees have smaller maximal frequency. Each polynomial is therefore nonzero as a polynomial. By the Hermite–Lindemann theorem $e^{i\chi}$ is transcendental at a nonzero algebraic $\chi$. It cannot be a root of either polynomial. This argument establishes nonvanishing without a lower bound on the size.

For a fixed degree with quiet initial data the local boundary response starts as $\mathcal L_\ell[f_m/a^m](\tau)=3a(0)^{-m} f_{m+1}(\tau)+O(\tau^{m+2})$. Indeed in the [characteristic integral equations](waves.md), the rescaled field is $O(\tau^{m+1})$ on the short initial triangle by boundedness of the coefficients and iteration. The boundary feedback proportional to the field is then $O(\tau^{m+1})$ and the incident derivative, an integral of the field, is $O(\tau^{m+2})$. The leading boundary term is the integral of $3a^{5/2} f_m/a^m$ against conformal time $d\tau/a$, followed by division by $a^{3/2}$ at reception. At finite $N$ the expansion can be summed. Thus for $Q_s\ne0$ at each receiver,

$$
\frac{H_+}{H_\times}=
-\frac{\tau}{8a(0)}\,\frac{A_N(\chi)}{B_N(\chi)}+O(\tau^2)
\qquad(\tau\downarrow0,\ N\ \text{fixed}).
$$

As a check, retaining only $\ell=2$ gives a paired deficit at any **common sample time** where both ratios are defined of

$$
10^6\left[1-\frac{\tan(2/47)}{\tan(10/47)}\right]
\simeq 802908.127\ \mathrm{ppm}.
$$

The two temporal responses cancel in this example, regardless of the background. A projection can therefore create a large apparent contrast even when it carries no information about the flight times. It spreads the imposed pulse over the sphere, or equivalently filters the measured field using data from the whole sphere. The point-source arrival limit involves removing the cutoff before interpreting the local front. The fixed-$N$ expansion supplies no error bound uniform in $N$.
