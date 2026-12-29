# What does a short interaction supply on its own?

[All cutoffs](switching.csv) · [Phase scan](rotation.csv) · [Empty higher modes](triplets.md) · [Vacuum checks](vacuum_check.py)

The available conformal time $L$ ranges from 0.01794 to 0.12963 in the simulations. Even the slowest nonzero allowed frequency mismatch, 2, rotates by less than 0.26 radians. Dropping all nonresonant terms has no general justification on this interval. We therefore retain the **entire normal-ordered vertex** at first order in amplitude and calculate the coefficient of $\lambda^2$ in probabilities that start at zero.

There is a cost. Switching a coupling on and off externally supplies or removes work. The free field energy need not remain fixed. A comparison to the vacuum separates a possible source of signal from the previously excited field. It does not give the work on the occupied state by subtraction.

## Finite pulse and oscillator test

Use the [same normalization](moments.md), $U=16\pi^2$, and write $-L\le\eta\le0$, ending at $R=4$. In this test $g=140s^3(1-s)^3$, $s=1+\eta/L$, zero outside. It has unit average and two continuous derivatives at the joins. Its transform is

$$
 I(\omega)=\int g(\eta)e^{i\omega\eta}d\eta
 =L e^{-ix}105\,j_3(x)/x^3,\quad x=\omega L/2 ,
$$

where $j_3$ is a spherical Bessel function and $I(0)=L$. This follows by integrating $(1-y^2)^3 e^{ixy}$ on $[-1,1]$. The same area in the resonant model gives exactly the same unitary as a constant coupling.

Set $F_n(\eta)=u_ne^{in\eta}+v_ne^{-in\eta}$, the coefficient of a creation operator in the basis annihilating the incident state. A scalar or a two-excitation contraction of the vertex cannot give odd homogeneous count. A two-excitation singlet has both levels equal. Four creations with three homogeneous legs and one higher harmonic also vanish. With one homogeneous leg the three other levels must have $|b-c|<d<b+c$ and $b+c+d$ odd. Each such triple has character multiplicity one. If $D$ denotes the coefficient of $\lambda^2$ in the probability of odd homogeneous count, we obtain

$$
 D=\frac{2}{3U^2}
 \sum_{b,c,d=2}^M{}'
 \left|\int g F_1 F_b F_c F_d\,d\eta\right|^2 .
$$

The prime imposes the triple rule on ordered levels. Four choices for the homogeneous leg and the remaining $3!$ contractions give $(4/12)^2\,3!=2/3$. The integral coherently adds **all sixteen** frequency choices. Keeping only zero frequency reproduces the initial resonant coefficient exactly. The column odd_without_resonance drops zero frequency before squaring, so the two parts need not add as probabilities.

[Direct summation](switching.py) combines permutations of sorted triples. The [second method](rotation.py) integrates on two time axes with Gauss–Legendre quadrature. At fixed $\eta,\eta'$ the angular sum is the Haar integral of

$$
 \left[\sum_{n=2}^M F_n(\eta)\overline{F_n(\eta')}\,\chi_n(\theta)\right]^3,\qquad
 d\mu=\tfrac{2}{\pi}\sin^2\theta\,d\theta.
$$

A sine transform uses the $2M-1$ interior angles $k\pi/(2M)$. This Gauss–Chebyshev rule of the second kind integrates polynomials in $\cos\theta$ through degree $4M-3$, sufficient even for the four-leg vacuum check. Contract the resulting two-time kernel with the two possible homogeneous exponentials to get a positive two-by-two Gram matrix $G$ including the prefactor. Then

$$
 D(z_1)=\frac{G_{00}+|z_1|^2G_{11}+2\operatorname{Re}(z_1G_{01})}{1-|z_1|^2}.
$$

The full phase range follows by replacing the real part with $\pm|z_1G_{01}|$. The sign flip is a relative phase operation on the incident state at fixed readout clock. It changes no incoming number law. The [control](triplets.md) shows why a large response can occur with all higher levels empty.

## Exact empty-field cost at weak coupling

Let $P_2$ be the coefficient of $\lambda^2$ in the probability of leaving the free vacuum and $W_2$ that in the change of free conformal energy from vacuum. The level cutoff can now be removed at the level of these coefficients when the indicated sums converge. Normal ordering leaves four creators. At total frequency $2j$, the ordered angular sum of $T^2$ is $j^2(j^2-1)/12$. One derivation pairs the four legs into two ordered pairs with energies $s$ and $2j-s$. The [pair decomposition](projector.md) gives multiplicity $r$ for dimension $r$ on each side when both energies are at least $r+1$ and of parity opposite to $r$. For fixed $r$ there are $j-r$ possible $s$, hence $\sum_{r=1}^{j-1}(j-r)r^2$. A finite cutoff changes the two multiplicities to $\min(r,2M+1-s)$ and $\min(r,2M+1-2j+s)$ on the allowed pair sums.

The factor $4!/12^2=1/6$ yields

$$
 P_2=\frac{1}{72U^2}\sum_{j\ge1}(j^4-j^2)|I(2j)|^2,\qquad
 W_2=\frac{1}{72U^2}\sum_{j\ge1}2j(j^4-j^2)|I(2j)|^2 .
$$

For the sextic profile, $\int(g')^2=280/(11L)$ and $\int(g'')^2=1120/L^3$. The table gives the exact continuum probability coefficient, and the work sum through $J_0=200000$ with a separate upper bound on its remainder. For $x>3000$ the sine and cosine representation of $j_3$ gives $|105 j_3(x)/x^3|<106/x^4$. Integrating a $j^{-3}$ tail gives $106^2/(72U^2 L^6J_0^2)$.

## A lower bound independent of the switching shape

Assume a real spatially uniform profile of support length $0<L<\pi$ with $\int g=L$ and square-integrable second weak derivative after extension by zero. Thus $g=g'=0$ at the endpoints. Extend periodically with period $\pi$. Parseval for the frequencies $2j$, with positive and negative frequencies paired, gives

$$
 P_2=\frac{\pi}{2304U^2}\mathcal A[g],\qquad
 \mathcal A[g]=\int[(g'')^2-4(g')^2]\,d\eta.
$$

Periodizing the supported derivative on the shorter interval of length $L$ and using its zero mean gives $\int(g'')^2\ge(2\pi/L)^2\int(g')^2$. This makes the quadratic form strictly positive. For $x=\eta+L/2$ set

$$
 J=\sin L-L\cos L-\tfrac13 L^2\sin L,\qquad
 g_*=\frac{L}{J}\left[\cos(2x)-\cos L+
  \frac{2\sin L}{L}(x^2-L^2/4)\right].
$$

The bracket vanishes with its derivative at both endpoints. For $0<x<L/2$ its derivative is negative since $\sin(2x)/(2x)>\sin L/L$, so $J$, the integral of the bracket, is positive. The profile obeys the area constraint and $g_*''''+4g_*''=16\sin L/J$ inside. Integration by parts against any clamped variation of zero integral removes the cross term. Thus

$$
 \mathcal A[g]=16 L\sin L/J+\mathcal A[g-g_*],\qquad
 P_2\ge \frac{\pi L\sin L}{144 U^2 J}.
$$

The bound scales as $L^{-3}$ for short durations, since $J\sim L^5/45$. Moreover, with positive weights proportional to $(j^4-j^2)|I(2j)|^2$, the weighted average of $1/j^2$ is at most $\sum j^2|I|^2/\sum j^4|I|^2$ by Cauchy–Schwarz. This ratio is at most $(L/\pi)^2$ by the derivative inequality. Convexity then gives **$W_2\ge(2\pi/L)P_2$**. This work inequality need not be sharp.

The minimizing profile has nonzero second derivative at the endpoints. Integration by parts gives a leading Fourier term proportional to $(e^{-2ijL}-1)/j^3$ with corrections of order $j^{-4}$. The work series contains a positive multiple of $\sum\sin^2(jL)/j$, divergent for every $0<L<\pi$. So **the profile minimizing the probability has infinite mean work at this order**. In the class with finite work the probability bound is an infimum, approached by smooth compactly supported approximations converging with two derivatives in the square-integral norm, rescaled to the prescribed area. The sextic used in the comparisons has finite work.

## Limits of the calculation

The lower bounds apply to continuum weak-response coefficients for a fixed profile, a free incoming vacuum and one specified vertex. They do not bound arbitrary finite-cutoff control protocols or supply a nonperturbative excitation probability. The smallest reference interval has $P_2\simeq10.60$ for the sextic in the continuum. Substituting unit coupling would give an impossible probability. The resonant speed bound at unit coupling belongs to a different, exactly defined evolution. Applying it to the switched local interaction would miss the work channel.

A physical model must supply the switching dynamics, pay for the work and account for the field's stress on the receiver. An always-present coupling also changes the initial vacuum and activation calculation. No renormalized interacting stress tensor or conversion to Standard Model particles is assumed here.
