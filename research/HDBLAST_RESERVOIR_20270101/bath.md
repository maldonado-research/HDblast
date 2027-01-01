# Which input supplies the force fluctuations?

[Study](README.md) · [Numerical checks](bath.py)

**The incident bulk channel supplies the fluctuations of the spring force in the ideal circulator.** A coherent incident wave carries vacuum noise even if the return channel is empty. A warm line attached to the dump sends its fluctuations into the bulk. A separate warm friction term requires a separate coupling to the field.

This result concerns a stationary patch, one real mode and a fixed bias. It gives a passive mechanical realization of the response and a quantum normalization check. Extending it to a time-dependent geometry requires a choice of canonical variables and transport of the bath degrees of freedom.

## Power balance at the spring

Use a unit-mass coordinate $Q$ with $v=\dot Q$ and potential $U(Q)$ bounded below. Write $a_i,b_i$ for derivatives of the incoming and outgoing profiles on unit-impedance lines. Each line has energy density $(\dot q_i^2+q_i'^2)/2$ and incoming power $a_i^2-b_i^2$. For the order bulk, mechanical end, dump, use the gyroscopic boundary term $-q^T G\dot q/2$ with boundary values collected in $q$. At the junction it gives

$$
 a-b=G(a+b),\qquad
 G=\begin{pmatrix}0&-1&-1\\1&0&-1\\1&1&0\end{pmatrix},
 \qquad (b_B,b_M,b_D)=(a_D,-a_B,-a_M).
$$

The skew matrix does zero work. The orthogonal routing preserves the commutators of equal-impedance waves at each frequency. Bias reversal transposes the routing matrix. The physical source of the bias remains unspecified.

Take zero mechanical line length. The end coordinate $\psi$ couples through $\sqrt{\gamma}\,q_M\dot\psi-k(\psi-Q)^2/2$ in the Lagrangian. Variation gives $a_M-b_M=\sqrt{\gamma}\,\dot\psi$ and $F=k(\psi-Q)=-\sqrt{\gamma}(a_M+b_M)$. For the fully aligned incident channel,

$$
 F=2\sqrt{\gamma}\,a_B-\gamma\dot\psi,\qquad
 b_D=a_B-\sqrt{\gamma}\,\dot\psi=F/\sqrt{\gamma}-a_B,
 \qquad \tau=\gamma/k.
$$

Consequently

$$
 \tau\dot F+F=2\sqrt{\gamma}\,a_B-\gamma v,\qquad
 a_B^2-b_D^2=F\dot\psi=Fv+\frac{d}{dt}\frac{F^2}{2k}.
$$

The return $b_B=a_D$ cancels the incoming dump power in the sum over lines. These identities use classical powers. For operators one symmetrizes cross products with the same bandwidth regulator throughout, and subtracts the reference vacuum flux when reporting excess power. The spring stores positive energy. An unforced passive termination can return that energy.

Use $e^{-i\omega t}$ for harmonic time dependence, so the transfer functions are conjugates of those in the positive-exponent convention. For stationary histories,

$$
 F=2h_\gamma a_B-Z_\gamma v,\qquad
 h_\gamma=\frac{\sqrt\gamma}{1-i\omega\tau},\qquad
 Z_\gamma=\frac{\gamma}{1-i\omega\tau},\qquad
 |h_\gamma|^2=\operatorname{Re} Z_\gamma.
$$

The causal velocity kernel is $K(t)=(\gamma/\tau)e^{-t/\tau}$ for $t\ge0$. Its real impedance is positive. At a finite start time the initial spring force contributes a homogeneous transient.

## Quantizing the incoming wave

Write $[Q,P]=i\hbar_*$ with $P=v$ for the coordinate coupling below. In the scaled real-mode convention $\hbar_*=2$. Frequencies are in units of a chosen reference frequency $\Omega_{\rm ref}$ and $\Theta=k_B T/(\hbar\Omega_{\rm ref})$. The physical Planck constant in the temperature conversion stays fixed under quadrature rescaling. In Hubble units replace $\gamma,\tau$ by $g,d$ and $\Gamma,\tau_\Gamma$ by $q,d_\Gamma$.

For fluctuations about the coherent mean, define $S_A^>(\omega)=\int dt\,e^{i\omega t}\langle A(t)A(0)\rangle$ and $S_A(\omega)=[S_A^>(\omega)+S_A^>(-\omega)]/2$. For an incoming wave,

$$
 a(t)=\int_0^\infty\frac{d\nu}{\sqrt{2\pi}}
 \sqrt{\frac{\hbar_*\nu}{2}}
 \left[-i b_\nu e^{-i\nu t}+i b_\nu^\dagger e^{i\nu t}\right],
 \qquad [b_\nu,b_{\nu'}^\dagger]=\delta(\nu-\nu').
$$

Here $b_\nu$ is a mode annihilation operator. The normalization gives excess power $\int_0^\infty d\nu\,\hbar_*\nu n_\nu/(2\pi)$ for occupation $n_\nu$. For a thermal input $n_\nu=(e^{\nu/\Theta}-1)^{-1}$, so $S_a(\omega)=\hbar_*|\omega|(2n_{|\omega|}+1)/4$. Multiplying by $4|h_\gamma|^2$ gives the force noise $\xi=2h_\gamma a_B$ at prescribed field motion,

$$
 \boxed{S_\xi(\omega)=\hbar_*|\omega|\operatorname{Re}Z_\gamma(\omega)
 \coth\!\left(\frac{|\omega|}{2\Theta_B}\right)} .
$$

At zero temperature the hyperbolic factor is one. At $|\omega|\ll\Theta_B$ the spectrum approaches $2\hbar_*\Theta_B\operatorname{Re}Z_\gamma$. In particular, $4q\Theta$ for the warm branch assumes $\hbar_*=2$ and an effectively flat impedance over the frequencies used. The separate cold branch still contributes its vacuum term. With incomplete alignment a lossless mixer combines the drive and another incoming mode. Two independent vacua mixed with coefficients $\eta,\sqrt{1-\eta^2}$ retain the full vacuum spectrum.

The ordered spectra differ by $2\hbar_*\omega\operatorname{Re}Z_\gamma(\omega)$. Equivalently, with $K_e(t)=K(|t|)$,

$$
 [\xi(t),\xi(t')]=i\hbar_* K_e'(t-t').
$$

The derivative acts on the signed time difference. This commutator is independent of temperature. Replacing the operator by a commuting random force loses it.

## An oscillator realization and a finite start

The same mechanical impedance follows from a positive bath Hamiltonian with no directional routing required for the reduced dynamics. For one branch take

$$
 H=\frac{P^2}{2}+U(Q)+\frac12\int_0^\infty d\nu
 \left[\Pi_\nu^2+\nu^2\left(X_\nu-\frac{c_\nu Q}{\nu^2}\right)^2\right],
 \qquad c_\nu^2=\frac{2\nu^2}{\pi}\operatorname{Re}Z_\gamma(\nu).
$$

Use independent canonical oscillator pairs with commutator $i\hbar_*\delta(\nu-\nu')$. The quadratic term from completing the square has stiffness $\int d\nu\,c_\nu^2/\nu^2=K(0)=k$. It cancels the static shift when the oscillators relax. Solving $\ddot X_\nu+\nu^2 X_\nu=c_\nu Q$ and integrating the source by parts gives, for $t\ge0$,

$$
 \begin{aligned}
 \dot P+U'(Q)&=\xi_0(t)-K(t)Q(0)-\int_0^t K(t-s)v(s)\,ds,\\
 \xi_0(t)&=\int_0^\infty d\nu\,c_\nu
 \left[X_\nu(0)\cos\nu t+\Pi_\nu(0)\frac{\sin\nu t}{\nu}\right],\\
 K(t)&=\int_0^\infty d\nu\,\frac{c_\nu^2}{\nu^2}\cos\nu t.
 \end{aligned}
$$

Independent free thermal oscillators yield precisely the spectrum and commutator above. **The slip $-K(t)Q(0)$ belongs to this preparation.** Even when $\langle Q(0)\rangle=0$, its variance matters. Preparing oscillators displaced by the initial coordinate changes the state and generally the system momentum correlations. In a stationary scattering calculation the past history is already included. Setting a finite-time force perturbation identically to zero has no such justification.

For a regulated bath this distinction can also be seen by starting with a velocity coupling $\dot Q B$, $B=\int d\nu\,(c_\nu/\nu)x_\nu$. Its canonical momentum is $v+B$. Subtracting the total derivative $d(QB)/dt$ moves the coupling to $-Q\dot B$ and changes the momenta. The rotation $X_\nu=-p_\nu/\nu$, $\Pi_\nu=\nu x_\nu$ of the new bath pairs gives the Hamiltonian above. Independent initial states in these two sets of canonical variables generally describe different preparations. This stationary transformation does not prescribe the initial state of the expanding model.

## Check on a confined harmonic mode

Take $U=\Omega_0^2 Q^2/2$ and couple a second line $E$ through its own spring with parameters $\Gamma,\tau_\Gamma$. Use the same end equations, now with input and output on $E$. In channel order $(B,E)$ for inputs and $(D,E)$ for outputs, let $j$ label the two branches. Then

$$
 \chi^{-1}=\Omega_0^2-\omega^2-i\omega\sum_j Z_j,\qquad
 Q=2\chi\sum_j h_j a_j,\qquad
 S_{ji}=\delta_{ji}\frac{1+i\omega\tau_j}{1-i\omega\tau_j}
       +2i\omega\chi h_jh_i .
$$

The scattering matrix is unitary by $\operatorname{Im}\chi=\omega|\chi|^2\sum_j\operatorname{Re}Z_j$. The dump input separately goes to $B$. For independent inputs $S_Q=|\chi|^2\sum_j S_{\xi_j}$. Only when the input temperatures agree does the common thermal factor pull outside this sum in general. The field commutator follows from

$$
 \frac{[Q,P]}{i\hbar_*}
 =\frac{2}{\pi}\int_0^\infty d\omega\,\omega\operatorname{Im}\chi(\omega)=1 .
$$

For positive finite branch parameters and $\Omega_0>0$, passivity excludes growing poles and strictly positive dissipation excludes undamped real poles. Closing the contour of $\omega\chi$ above the real axis gives the last equality from $\chi\sim-1/\omega^2$. The steady symmetrized cross covariance vanishes by stationarity. Integrating $S_Q$ and $\omega^2 S_Q$ with measure $d\omega/\pi$ on positive frequencies yields the two variances.

As a dimensionless check take $\Omega_0=2$, $(\gamma,\tau)=(4,1/4)$, $(\Gamma,\tau_\Gamma)=(0.1,1/8)$, $\Theta_B=0$, $\Theta_E=3$, $\hbar_*=2$. These values test unequal response times independently of any cosmological fit.

| Contribution | $V_{QQ}$ | $V_{PP}$ |
|---|---:|---:|
| Bulk vacuum | 0.350636 | 3.691557 |
| Warm input including its vacuum | 0.043948 | 0.275357 |

The combined determinant is **1.565283**. Keeping the same susceptibility and dropping only the bulk fluctuations gives **0.012101**, below the canonical lower bound of one.

Run `python3 -IB bath.py`. The checks solve the junction boundary equations directly, integrate the resulting wave variances independently of the impedance calculation, and test the cosine transform and commutator sum rule. A separate 24-oscillator example diagonalizes the full stiffness matrix and compares the projected mean motion with the finite-start equation including slip. For the field and bath blocks $M,B$ of that propagation it verifies preservation of the commutator and tests $N+i\hbar_*(J-MJM^T)/2\succeq0$ at five times, with $N=B V_{\rm bath} B^T$ and $J_{12}=-J_{21}=1$. The finite bath tests the preparation algebra. It has recurrences.

## Bandwidth and scope

At finite $\tau$, $S_\xi\sim\hbar_*\gamma/(\tau^2|\omega|)$ in the vacuum tail. Equal-time force variance diverges logarithmically even though the stationary harmonic field variances above converge. In the strictly Ohmic limit $\tau=0$ the momentum variance also diverges logarithmically. Instantaneous force products, spring energy and abrupt switching need a material cutoff or a stated subtraction and smearing prescription. A change of spectral density also changes the causal kernel. In the velocity representation the stationary operator $B$ itself has an infrared divergence for this spectrum, so the canonical change of variables is stated with regulators in place.

These checks describe one ideal local channel. They supply neither a density of bulk modes per proper volume nor a law for thermalization, bias maintenance, or the stress carried by the full apparatus.
