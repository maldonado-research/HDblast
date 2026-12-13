# Which part of the particle current can feed the longer wave?

**The long wave perturbs the number of pairs born in each region.** In this linear response calculation the resulting current carries a memory of the long electric field at birth. When the long field reverses, that memory can push it farther in the new direction. Removing just the variation of the birth rate eliminates the observed gain. Allowing the particles to change direction substantially reduces the gain compared with a calculation that retains only the parallel response.

The sign restriction below concerns the first variation of the current about an isolated, positive short electric wave. The work is quadratic in the perturbation. We prove a sign for work weighted by the scale factor and compute both weighted and ordinary work. We keep local populations with no spatial transport, scattering, magnetic bending, occupation corrections or quantum phases.

## Numerical comparison

The short wave starts with 0.1% of the reference magnetic energy. In the two profiles its magnitude peaks on the same circle as the long wave or on a disjoint circle. We keep the full initial magnetic amplitude of the long wave as the normalization of its first variation.

| Time $s$ | Pulse | $K_3$, coincident maxima | $K_3$, disjoint maxima |
|---:|---:|---:|---:|
| 470400 | 0 | −2.3840 × 10⁻¹³ | +3.4961 × 10⁻¹⁴ |
| 470400 | 1 | −2.8938 × 10⁻¹³ | +5.9412 × 10⁻¹⁴ |
| 525600 | 0 | −1.5075 × 10⁻¹¹ | +1.0173 × 10⁻¹¹ |
| 525600 | 1 | −1.2336 × 10⁻¹¹ | +1.5950 × 10⁻¹¹ |

Negative $K_3$ means net gain by the long wave through the current. These exploratory times were chosen after inspecting the trajectories. Fields and clocks follow the [previous study](https://doi.org/10.5281/zenodo.25140746). The first table uses zero initial momentum for each charge and finite mass. At the first downward zero of the long electric coefficient, the projected current is still positive.

| Pulse | First short crest $s$ | First short dip $s$ | Long zero $s$, coincident | Projected current there |
|---:|---:|---:|---:|---:|
| 0 | 431699.83 | 461791.20 | 438302.73 | 3.6010 × 10⁻¹¹ |
| 1 | 424466.29 | 452756.17 | 431100.49 | 3.6516 × 10⁻¹¹ |

The controls at $s=525600$ below use coincident maxima. Numbers are in units of $10^{-11}$ of scaled comoving work. The two weighted terms sum to the weighted work. Each changed response is evolved separately.

| Long-wave work or control | Pulse 0 | Pulse 1 |
|---|---:|---:|
| Weighted contribution from rate variation, including its birth cost | −2.40319 | −3.74501 |
| Weighted contribution from velocity changes, zero initial momentum | +.89566 | +2.51141 |
| Ordinary work, zero initial momentum | −1.50753 | −1.23361 |
| Ordinary work, finite transverse birth momenta | −1.50745 | −1.23349 |
| Ordinary work, birth rate insensitive to the long wave | +.80579 | +1.21176 |
| Ordinary work, only the parallel differential response | −9.06687 | −14.62082 |

The last two controls start with zero birth momentum. The final control drops the perpendicular differential current including the change of direction of the birth current. It is a diagnostic of an incomplete response.

## Deriving the response

Use the normalized volume coordinate $t\in[0,1]$ with the short profile $\beta=\sqrt{11}\,t^5$. The long profile has length $\sqrt{2d}$, with $d=t$ for coincident and $d=1-t$ for disjoint maxima. Choose a local orthonormal frame $e_1,e_2,e_3$. The short profile is along $e_1$ and the long one makes a uniform angle $\psi$ in the $e_1,e_2$ plane. Write $y=y_{12}$ and $w=y_3$ at first order. The local electric coefficient is

$$
 \boldsymbol E = \beta y e_1
     +\delta\sqrt{2d}\,w(\cos\psi\,e_1+\sin\psi\,e_2).
$$

The derivative at $\delta=0$ defines the response. The short equation does not change to first order because the odd angular terms vanish. Put $d\eta=ds/\alpha$, $\alpha=a/a_0$, $A'=y$, $B'=w$, primes here denoting derivatives with respect to $\eta$. Both potentials start at zero. For particles born at $b$ write

$$
 v_b=\beta y_b,\quad
 Q_b=Q(v_b,\alpha_b)=\frac{q^2}{2\pi^3}v_b^2
              \exp[-\pi\mu^2\alpha_b^2/v_b],\quad
 Q_{v,b}=\left.\frac{\partial Q}{\partial v}\right|_b,\quad
 P=\beta(A-A_b).
$$

$Q$ counts both charges per unit $\eta$. For a transverse ring take $\ell^2=v_b z/\pi$ and average over $e^{-z}dz$ for $z\ge0$. The cold case sets $\ell=0$. Define $m=\mu\alpha$, $\omega^2=P^2+m^2+\ell^2$ and $\omega_b^2=\mu^2\alpha_b^2+\ell^2$. Write $\langle\cdot\rangle$ for the volume and ring average after angular integration. Where no subscript is given in instantaneous terms, take births at the current time, so $\omega_*^2=m^2+vz/\pi$ for the ring model and $\omega_*=m$ in the cold model.

For the unperturbed short wave,
$$
 J_{12}=\left\langle\beta\int^\eta Q_b\,\frac{P}{\omega}\,d\eta_b
                  +\beta Q\,\frac{\omega_*}{v}\right\rangle .
$$
The long current derivative is the sum of three terms,
$$
\begin{aligned}
 J_{\rm number}&=\left\langle d\int^\eta Q_{v,b}\,w_b\,\frac P\omega\,d\eta_b\right\rangle,\\
 J_{\rm velocity}&=\left\langle d\int^\eta Q_b
 \left(\frac1\omega+\frac{m^2+\ell^2/2}{\omega^3}\right)(B-B_b)\,d\eta_b\right\rangle,\\
 J_{\rm creation}&=\left\langle d\,\frac wv\,\partial_v(Q\omega_*)\right\rangle.
\end{aligned}
$$

The rate change is proportional to $\cos\psi$ and its projection onto the long mode gives another $\cos\psi$. The resulting factor is $2d\langle\cos^2\psi\rangle_\psi=d$. Velocity variations use both the parallel and perpendicular projections, each with weight $d$. The insertion current $Q\omega_*\boldsymbol E/|\boldsymbol E|^2$ has parallel differential coefficient $\partial_v(Q\omega_*/v)$ and perpendicular coefficient $Q\omega_*/v^2$. Their sum gives the creation term.

**Cancellation for rotating transverse rings.** At fixed $z$, write the momentum as $p=P e_1+\ell(\cos\chi\,e_2+\sin\chi\,e_3)$ with $\chi$ uniform. Differentiation of $p/\omega$ gives $I/\omega-pp^\top/\omega^3$. Its parallel component is $(m^2+\ell^2)/\omega^3$ and the average perpendicular component is $1/\omega-\ell^2/(2\omega^3)$. These multiply $B-B_b$. The birth distribution itself changes too.

* In the parallel derivative the width changes by $\ell/(2v_b)$ per unit perturbation of the birth field. The parallel velocity derivative from this change is $-P\ell^2/(2v_b\omega^3)$.
* In the perpendicular derivative the plane of the ring rotates. The birth momentum gains $-\ell\cos\chi\,e_1/v_b$ per unit perpendicular perturbation. Its averaged perpendicular velocity derivative is $+P\ell^2/(2v_b\omega^3)$.

The last two terms multiply the same $d\,Q_b w_b$ and cancel exactly. This uses both angle averages and the specified dependence of $\ell$ on the birth field. The apparently singular coefficients near the zero of $\beta$ are regular in the integrated derivative. On any compact interval of positive $y$ and positive mass the exponential in $Q_b$ suppresses every inverse power of $v_b$, and all polynomial moments of $z$ exist. More generally the force kernels have a mass gap and the instantaneous source extends smoothly as zero at vanishing field. This justifies the derivative at zero perturbation. The finite ratio of the local long and short fields need not be small near that spatial node.

## A sign theorem for the velocity response

Suppose $\alpha>0$ is nonincreasing, $y\ge0$ after the retained births, and the birth rate is nonnegative. For each earlier cohort the kernel

$$
 \kappa=\frac{\alpha}{\omega}\left(1+\frac{m^2+\ell^2/2}{\omega^2}\right)
$$

is nonnegative and nonincreasing. Indeed $\omega/\alpha$ increases as $\alpha$ decreases and $P\ge0$ increases. The fraction $(m^2+\ell^2/2)/(P^2+m^2+\ell^2)$ decreases under both changes since $m=\mu\alpha$ and the transverse label remains fixed. At a final time $T$, integration by parts gives

$$
 \int_b^T\!\kappa\,w(B-B_b)\,d\eta =
 \frac12\kappa(T)(B(T)-B_b)^2
 -\frac12\int_b^T\!\kappa'(B-B_b)^2\,d\eta\ \ge 0 .
$$

Multiplication by the positive cohort weights and integration proves $\int^T \alpha w J_{\rm velocity}\,d\eta\ge0$. Also $w J_{\rm creation}\ge0$ because $Q$ and $\omega_*$ are increasing functions of the positive birth magnitude. Consequently **a negative total weighted work requires a negative contribution from the perturbation of the number of earlier births**. The theorem covers the full isotropic transverse rings as well as the cold limit. It does not imply that a negative contribution occurs for every solution.

The two weighted rows in the table group the $Q_v\omega_*$ part of the creation term with the number response. The other creation part vanishes for cold births. For a nonnegative cumulative weighted component $F(T)$ starting at zero the ordinary work satisfies

$$
 \int^T \frac{dF}{\alpha}
 =\frac{F(T)}{\alpha(T)}-\int^T F\,d(1/\alpha)
 \ \ge -\big(1/\alpha(T)-1\big)\sup_{\eta\le T} F(\eta).
$$

Thus the sign theorem is stated for the weighted quantity. The ordinary work signs in the table are numerical results.

## Independent implementation

After preparing the historical inputs, run **python -I -B response.py**. The [driver](response.py) compiles the [history solver](response.cpp) and compares the two pulses and seven variants per pulse against [response.json](response.json). It uses the 16384-step incident inputs, linear interpolation and the scalar and shell equations without direct wave or particle feedback on gravity and the scalar. That omission is an approximation in the small-density regime. Pair currents do feed back on both wave equations. With $g$ the scalar coupling and $\lambda$ the conversion to clock $s$,

$$
 x_n=x_n(0)+\frac{n}{a_0\lambda}A_n,\quad
 \frac{dy_n}{ds}=\frac{g u-n/a}{\lambda}x_n-\frac{J_n}{\alpha},
 \qquad (A_{12},A_3)=(A,B).
$$

Set $x_{12}(0)=10^{-19}$ and $x_3(0)=\sqrt{.999\times10^{-35}}$. The code integrates by RK4 without currents to $s=384000$, where the smallest production exponent across space is still above 260 for either pulse. Three startup steps supply history to a fourth-order Adams–Bashforth integrator. The source remains below the retained threshold there. The reference short field stays positive on the sampled interval to $s=550032$.

A direct sum over earlier births uses a local endpoint correction to the time quadrature. For constant local field and radius over one or more steps let $h=\Delta s/\alpha$, $r=\omega_* /(hv)$. A cohort of age $kh$ contributes the longitudinal speed $k/\sqrt{k^2+r^2}$. Over $N$ steps the integrated speed plus birth cost divided by $h$ is $\sqrt{N^2+r^2}$. Subtract the trapezoidal sum over older cohorts and take $N$ large. The missing endpoint term is

$$
 S(r)=\frac12+\sum_{k=1}^\infty
 \left(1-\frac k{\sqrt{k^2+r^2}}\right).
$$

The code adds $hQS$ to the local short current before projection. The long differential correction after the angle average is
$$
 hd\, w\left[Q_v S+\frac Qv\left(S-\frac{m^2+\ell_*^2/2}{m^2+\ell_*^2}r S'(r)\right)\right],
$$
where $\ell_*^2=vz/\pi$ for a ring or zero for cold births. The sum and logarithmic derivative use 35 direct terms and an Euler–Maclaurin tail from 36 through its first derivative correction. This constant-field correction approximates a changing history. We test the discretization empirically.

The nominal, coarse and fine cold runs use $(\Delta s,\text{volume nodes},\text{largest retained exponent})$ of $(24,32,65)$, $(48,24,56)$ and $(12,32,80)$. Volume quadrature is Gauss–Legendre. The two finite-width runs use $(24,24,65)$ with four Laguerre nodes and $(48,32,65)$ with eight. At the fixed times the cold work changes by less than $1.4\times10^{-5}$ relative under refinement, and the two ring calculations agree to the same tolerance. Adding width changes the nominal work by less than .011%. Mode work residuals divided by current wave energy plus absolute integrated scalar and electric work stay below $3\times10^{-8}$. These checks do not enclose the error from linearization.

In the data, suffixes 0 and 1 on the fields denote coincident and disjoint maxima within a given pulse. Entries $y,w$ are comoving coefficients. The peak and dip use the physical short coefficient $y/\alpha^2$. The first zero records time and projected current. The snapshot keys K, U, D, E and T are ordinary work, ordinary work from variation of the rate including its birth cost, that same contribution weighted by $\alpha$, the remaining weighted contribution and the ordinary perpendicular work. The maximum sampled $|w/y|$ from $384000$ to $525600$ is below .00926 for the nominal response. Extrapolation to times when the long coefficient becomes comparable to the short one would require a nonlinear calculation.
