# Can particles left over from the first crossing block the second?

[Study guide](README.md) · [Numerical returns](return.csv) · [Calculation](return_test.py) · [Repeated-crossing criterion](bound.md)

**For the high-transfer example, very little survives until the next zero.** We follow the 40 strong-drag cases with one Dirac species and $\lambda=\Gamma_{\rm rest}/m_\psi=10^{-4}$. At the second zero, a conservative estimate of the net transfer under a Gaussian crossing map is at least 0.4991% of the incoming kinetic energy even allowing adverse phases. The map is an additional microscopic assumption. Its use at every subsequent crossing is unproved.

The one-species example exceeds the [trial mass scale](scales.md). Its transfer is a formal test within the assumed equations.

## A bound using only the first-turn state and the seed

Use the [kinetic conventions](kinetic.md) with $a=1$ at the first zero, $K=k_*/m_\phi$, $U_*$ the speed just before that event and $z=KS/U_*$. At the first turn $S=S_t>0$. The momentum part of the energy of the surviving particles is $R=\sum_j n_j p_j$, where $n_j$ is the physical population density in each bin and $p_j$ the magnitude of the physical momentum, in consistent units. At a mass zero $R=\rho_\psi$.

For a momentum cutoff $k$ in units of $k_*$ at the first crossing, particles below the cutoff have $p/E_\psi\le k/(a_t z_t)$ at the turn. The higher-momentum part of $R$ cannot exceed its original Gaussian value redshifted to the turn. The exact tail of the seed momentum integral gives

$$
 R_t\le \rho_{\psi,t}\frac{k}{a_t z_t}
     +\frac{f_0 U_*^2}{a_t^4}(1+\pi k^2)e^{-\pi k^2},
 \qquad f_0=0.16/\pi^3.
$$

For the inward leg assume no new particle production until the zero, free redshift of momenta, no inverse decay, and a restoring force $F\ge0$ on $S>0$. Write $E=S^2+U^2$ and $\theta=\operatorname{atan2}(S,U)$, which advances from $\pi/2$ to $\pi$. Since $U<0$, $E'=-6yU^2-2UF\ge-6yU^2$ and $R'\le-4yR$. Therefore

$$
 (\ln(R/E))'\le y(6\cos^2\theta-4)\le2y_t\cos^2\theta.
$$

The angle obeys $\theta'\ge1+c\sin2\theta$ with $c=3y_t/2$. By reflection about $3\pi/4$ the integral of $2\cos^2\theta/(1+c\sin2\theta)$ over the inward arc is the same as that of $1/(1+c\sin2\theta)$. This also bounds the inward duration. At the next zero,

$$
 T_{\rm in}=\frac{\pi/2+\arcsin c}{\sqrt{1-c^2}},\qquad
 r=\frac{\rho_{\psi,2}}{U_2^2}\le e^{y_t T_{\rm in}}\,\frac{R_t}{S_t^2}.
$$

Here $U_2<0$ is the velocity before the second crossing. With $k=2.6$ the result is $r<1.76\times10^{-6}$ in all 40 cases, even if the decay stops at the turn.

## Include decay and then integrate directly

If the same decay law remains active, the incoming particles are depleted further. Since the nonradiative density $L=E+\rho_\psi$ cannot increase, $|U|\le\sqrt{L_t-S^2}$. For $\kappa\le k$ the optical depth increases at rate $\lambda K z^2/\omega\ge\lambda K [z-k/a_t]_+$. Use $d\sigma=-dS/|U|$ on this leg. After using the positive part to replace $|U|$ by its upper bound inside the integral we may lower the result by dropping that positive part. This gives

$$
 \Delta\tau_{\rm opt}\ge\lambda K\left[
 \frac{K}{U_*}\left(\sqrt{L_t}-\sqrt{\rho_{\psi,t}}\right)
 -\frac{\pi k}{2a_t}\right].
$$

Use $k=3$ and multiply only the low-momentum term in the estimate of $R_t$ by the resulting survival factor before applying the angular bound. The extra optical depth exceeds 12.49 and $r<8.1\times10^{-12}$. This estimate uses the assumed rate and neglects inverse reactions.

Independently we integrate the kinetic equations until $S=0$ with no extra impulse in between. Relative to the first zero the second arrives at mass time 2.9372–2.9388, with speed 0.04144–0.04195. The computed $r$ is about $1.78\times10^{-13}$ to $2.55\times10^{-13}$. Small changes in the decay model could change these tiny numbers substantially. They are included to test the bound and the optical-depth integration.

## A phase-independent lower bound on the next transfer

Adopt the two-level transition map used for successive fermionic crossings in [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018). Take the incoming occupation $n$ per state and the empty-state probability $P$ of the new passage. For equal particle and antiparticle occupations, a positive two-level density matrix of trace one has coherence magnitude at most $\sqrt{n(1-n)}$. A unitary mixing with transition probability $P$ gives

$$
 \delta n=P(1-2n)+2\sqrt{P(1-P)n(1-n)}\cos\varphi ,
$$

where allowing $\cos\varphi$ throughout $[-1,1]$ also covers reduced coherence. The occupation change can have either sign in a bin. In the old momentum coordinate use

$$
 P=\exp[-\pi\kappa^2 U_* /(a_2^2 |U_2|)],\qquad
 d\mu=\frac{4Nh^2 U_*^2}{\pi^2 a_2^4 U_2^2}\,\kappa^3 d\kappa .
$$

The massless energy integrals satisfy $\int n\,d\mu=r$, $\int P\,d\mu=f_0$, and $\int P^2\,d\mu=f_0/4$ by a rescaling of momentum. Thus even fully destructive interference obeys

$$
 q_2=\int\delta n\,d\mu\ge
 f_0-2r-2\sqrt{r\int P(1-P)\,d\mu}
 = f_0-2r-\sqrt{3f_0r}.
$$

The first, weaker survival estimate already gives $q_2>0.004991$. In the direct calculation the extreme phase choices give values between 0.00516018 and 0.00516031. This is a fraction of **incoming scalar kinetic energy** invested in new momentum energy. No immediate visible heat of that amount is implied.

The [conditional long-time exclusion](bound.md) uses a threshold $T_z/J(X_{\min})$ that ranges from 0.004081 to 0.004928. A uniform lower bound strictly above each case's threshold at **every** subsequent crossing would preclude reaching the illustrative excess 0.10, provided the other hypotheses continue. The computed second passage clears this threshold. A later one may fail it. A positive net change suffices for the momentum energy to grow across this one event, irrespective of the signs in individual bins.

The Gaussian at the second zero, the loss of coherence implicit in kinetic propagation between zeros, the absence of further production between crossings and the oscillator potential are assumptions. The [direct spinor calculation](mode.md) probes the first vacuum passage. It does not solve the many-body quantum evolution on the return. A unitary description including the decay products could change the map.

## Replay details

The return calculation refines the step in $\ln(1+K\sigma)$ from 0.00125 to 0.000625 and the Legendre grid from 64 nodes on $[0,5]$ to 96 on $[0,5.5]$. Relative changes were below $4\times10^{-7}$ even for the residual density ratio. Independent DOP853 and Simpson integration checks two returns. The analytic Gaussian tail estimates above refer to the continuum model. The trajectories supplying the turn states are numerical.

In [return.csv](return.csv), **sigma_return** starts at the first zero. **r_max** uses the bound without continued decay, **optical_min** and **r_decay_max** use continued decay. **guaranteed_min** uses the weaker bound. **no_interference** and **phase_span** are the central transfer and maximum absolute interference correction in the numerical continuation. **minimum** and **maximum** include the two phase extremes. **repeat_threshold** applies only with the additional assumptions in the repeated-crossing test.
