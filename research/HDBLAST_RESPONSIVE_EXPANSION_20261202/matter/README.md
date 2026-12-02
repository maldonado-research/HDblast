# Evolving the neutral particle source as the shell expands

The neutral fields still carry energy when charged pairs first appear. Their density and decay rate can respond to a change in radius, expansion rate and axial electric field. We evolve those fields alongside the particles. An independent solver first checks the equations by giving the neutral system its original input histories. Across six histories it recovers the final comoving charged rest mass within $4.4\times10^{-8}$ relative and the scalar position within $1.8\times10^{-11}$ at every recorded knot. [Results](results.json) · [Implementation for live trajectories](source.hpp) · [Independent integration](source.py)

## Matter equations

At these formation events the scalar $\phi$ has passed the end of the potential and gauge release at $\phi=0.5295$. Above that value the potential is zero, the gauge coefficient is constant at $K=2.54$, and both derivatives vanish. The original radiation fluid starts empty and has zero production in this model. The neutral oscillator has already passed the phase-resolved excitation stage and entered the parent's adiabatic, zero-mean-pressure description. This continuation inherits that approximation. It would have to be reconsidered if the scalar returned to the interaction region. [Parent scalar, potential and gauge definitions](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp) · [Parent adiabatic matching](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/envelope/build.py)

Write $Y$ for twice the daughter mass times the neutral oscillator's comoving occupation, and $D$ for the released comoving rest mass. The model measures both per unit angular volume. Let the neutral parent mass be $2m_d R(\phi)$, and let $\pi=\dot\phi$. The normalized mass function increases smoothly from 0.95 to 1.05, centered at $\phi=0.53$ over width 0.003. We reuse the parent's smooth logistic step. With $a$ the shell radius, the neutral density and pressure are

$$
e_N=\tfrac12\pi^2+R Y/a^3,\qquad p_N=\tfrac12\pi^2.
$$

The equations in wall proper time are

$$
\dot\phi=\pi,\quad \dot\pi=-3H\pi-R'(\phi)Y/a^3,\quad
\dot Y=-\Gamma Y,\quad \dot D=\Gamma Y.
$$

It follows that $Y+D=Y_0$ for continuous birth weights with $D_0=0$. The force $-R'Y/a^3$ transfers energy from the driver to the increasing parent mass. Differentiation gives $\dot e_N+3H(e_N+p_N)=-R\dot D/a^3$. Charged daughters on creation have Lorentz factor $R$, supplying exactly the opposite energy term in the continuous kinetic distribution. Finite sampling represents these births by equal-weight pairs. The particle calculation checks the difference between sampled and continuous rest mass. [Live particle evolution](../live/)

For $R>1$ set $s=\sqrt{R^2-1}$ and $\Gamma_0=40R(1-R^{-2})^{3/2}$. Otherwise the decay rate is zero. A daughter's initial polar cosine $u$ relative to its charge's primary-field axis is drawn with weight

$$
w(u)=\min\left(1,\frac{|c-du|}{T}\right),\qquad
c=Hs+R R'\pi/s,\quad d=Q E_z,\quad
T=\frac{\pi_{\mathrm{circ}}^2}{6}\frac{\mathcal A}{m_d^4}
    \frac{\Gamma_0 Y}{a^3 s^2}.
$$

Here $\pi_{\mathrm{circ}}$ denotes the circle constant, $\mathcal A$ is the inherited microscopic normalization and $Q=10^7$. Define $\Gamma=\Gamma_0\int_{-1}^1 w(u)\,du/2$. The two charges are emitted with opposite momenta. The C++ function integrates the clipped piecewise-linear weight and inverts its cumulative distribution to sample birth angles. A separate adaptive quadrature checks 48 field, mass and quantile combinations, including both field signs, zero field, the closed channel, partial availability and saturation. [Original angular source](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/feedback/feedback.py) · [Angular checks](check.cpp)

## Initialization and controls

The input is the last recorded step with zero daughters immediately before their first appearance. The archived scalar gives $\phi_0$. The archived target $T$, radius and decay mass at the first open-channel step determine $Y$ there. Adding the recorded $D$ recovers $Y_0$. The inferred sum is constant to within $2\times10^{-10}$ relative across all later open-channel knots. Subtracting the field and neutral-parent energy from the total density at the first knot gives the driver's kinetic energy. The scalar was increasing, so we choose the positive square root for $\pi_0$. An independent time derivative of the archived scalar gives the same initial velocity within $2.1\times10^{-8}$ relative.

| At first formation, finest radial resolution | Original launch | Stronger launch |
|---|---:|---:|
| Scalar velocity $\pi_0$ | 0.14271532 | 0.31348994 |
| Neutral rest content $Y_0$ | 0.002127849 | 0.002088272 |

On the original finest background, angular blocking suppresses the accumulated rest source by about 3.18 parts in ten million relative to the accepted amount. Its effect at the stronger launch is about 3.35 parts in a billion. The driver retains the full angle-dependent rate and recoil in every live step. This small suppression on the tested histories places no restriction on other field amplitudes or geometries.

For the independent check, SciPy's DOP853 integrator evolves $\log(Y/Y_0)$ together with the driver, sampling the archived $a,H,E_z$ in proper time. The maximum step is 0.0008 model units and the tolerance is $10^{-11}$ relative. Direct checks also exercise the public C++ rates and angular sampling code. [Parent histories](../../HDBLAST_POSTBIRTH_LAUNCH_20261202/parent/) · [Numerical controls](results.json)
