# A clock can keep its mean energy and still change

[Study guide](README.md) · [Externally timed comparison](reservoir.md) · [Rational checks](autonomous.py)

**Can the system time its own release?** Replace the external control by a moving quantum degree of freedom. The interaction now depends on where the clock is, and the total Hamiltonian has no explicit time dependence. We can prove three things for one such model.

* At the stated readout the probability of finding a pair with the clock beyond the interaction region exceeds **0.176%**.
* There is a unique energy-store gap in $[0.0125,0.0155]$ for which the clock's mean energy is unchanged at that readout, averaging over all outcomes. It lies within 0.00013 of the balancing gap for the externally timed pulse.
* Even at that setting, the clock energy **variance increases** by more than $8\times10^{-9}$ in squared energy units. The clock cannot be treated as returned to its freely evolved state.

The store starts excited, and the clock starts with about 16 times the bare parent energy. Preparation is a substantial assumption. This is a finite-time construction. It proves neither permanent separation nor an observational claim about the early universe.

## 1. A static Hamiltonian

Use the [narrow band and two-level store](reservoir.md) with $g=0.015$, $0\le d\le0.04$ and store gap $\omega$ in the stated bracket. Write $\Pi$ for the pair projector, $D=\delta+\omega$ and $x=d-D$. After subtracting the initial parent plus excitation energy, set

$$
 H_0=0\oplus x,\quad V=g\begin{pmatrix}0&\langle v|\\|v\rangle&0\end{pmatrix},\quad
 B(q)=H_0+h(q)V,\quad
 \mathcal H=|P_q|+B(q),\qquad P_q=-i\partial_q.
$$

Here $q$ is an internal coordinate on the line. The fixed spatial profile $h(q)=\sin^2(\pi q/U)$ on $[0,U]$ vanishes elsewhere. The two operators acting on distinct factors carry the corresponding implicit identities. The kinetic energy is the absolute momentum, chosen to transport positive frequencies at speed one while keeping energy bounded below. This is an idealized nonlocal dispersion relation. The bounded internal perturbation makes $\mathcal H$ self-adjoint on the domain of $|P_q|$ and bounded below. This choice differs from the [earlier scattering clock](../HDBLAST_WORK_20261215/clock.md) with quadratic kinetic energy.

Take $K=8$, $L=4U$, $T=L+U<491$. Prepare the excited store with a bare parent $e_p$ and no pairs. The initial wave function is

$$
 \Psi(0,q)=e^{iKq}\chi(q)e_p,\qquad
 \chi(q)=\sqrt{16/(5L)}\sin^3(\pi(q+L)/L)\,\mathbf 1_{[-L,0]}(q).
$$

The incoming clock is normalized and its initial interaction energy vanishes. Its mean kinetic energy is between $K$ and $\sqrt{K^2+\|\chi'\|_2^2}<8.000008$, by $\langle P_q\rangle=K$ and the second moment. All times and energies use the [same units](energy.md). The full experiment lasts $5U$. A reference trajectory spends only $U$ inside the profile.

## 2. A translation we can solve

For comparison replace $|P_q|$ by $P_q$. Only this reference generator is unbounded below. Solve $i\psi'(q)=B(q)\psi(q)$, taking $\psi=e_p$ before zero. Continue it as $e^{-iH_0(q-U)}\psi(U)$ beyond the profile. The reference evolution is exactly

$$
 \Phi(t,q)=e^{iK(q-t)}\chi(q-t)\psi(q).
$$

Substitution verifies the equation using $H_0 e_p=0$. At $T$ the support lies in $[U,U+L]$. The reference pair probability $P_r$ and mean internal energy $W_r$ equal the final probability and mean pulse work in [the timed example](reservoir.md). In particular the mean of $B$ here equals the mean of $H_0$. The reference includes the outgoing internal phase, which matters for clock fluctuations.

For any spatial envelope $f$ with three square-integrable derivatives,

$$
 \|(|P_q|-P_q)e^{iKq}f\|_2\le\frac{8}{27K^2}\|f'''\|_2 .
$$

In Fourier space maximize $2(s-K)/s^3$ over $s\ge K$ for the negative-frequency tail. Duhamel's formula and unitarity of the actual evolution now bound $\|\Psi(T)-\Phi(T)\|$ by $8T/(27K^2)$ times a uniform third derivative bound for $\chi(q-t)\psi(q)$.

Here are the constants for reproducing the estimate. Put $b=0.0274\ge\|H_0\|$, $v_*=0.001223\ge\|V\|$, $M=b+v_*$, $M_1=v_*\pi/98$, $M_2=2v_*(\pi/98)^2$. Integration of the pair equation gives $\|\Pi\psi\|\le v_* U/2<\alpha=0.061$ for all $q$. Hence the first three derivatives of $\psi$ have respective bounds

$$
 b_1=b\alpha+v_*,\qquad b_2=M b_1+M_1,\qquad b_3=M b_2+2M_1 b_1+M_2 .
$$

By the two sine harmonics of $\chi$, $c_j=\|\chi^{(j)}\|_2=(\pi/L)^j\sqrt{(9+3^{2j})/10}$ for $j=1,2,3$. The extended $\chi$ is twice continuously differentiable and $h$ once continuously differentiable. The required weak derivatives have no endpoint delta terms. Thus

$$
 C=c_3+3c_2 b_1+3c_1 b_2+b_3<0.000017,\qquad
 \|\Psi(T)-\Phi(T)\|\le\frac{8T C}{27K^2}<\varepsilon=0.00004.
$$

For the joint projection onto a pair and $q\ge U$, the reference norm is $\sqrt{P_r}>0.04210$. The actual probability exceeds $(0.04210-\varepsilon)^2>0.00176$. Its ratio to the **reference** exposure $3g^2U/8$ exceeds 0.213. The clock probability still inside the interaction region is at most $\varepsilon^2$. The magnitude of the mean interaction energy is below $v_*\varepsilon^2<2\times10^{-12}$. At zero mean clock loss the mean internal shift is bounded by the same amount. No conditioned clock energy after a sharp position measurement is assumed.

## 3. Mean energy and the balancing gap

Conservation for the actual static Hamiltonian gives the exact mean kinetic loss

$$
 W_c=\langle|P_q|\rangle_0-\langle|P_q|\rangle_T=\langle B\rangle_{\Psi(T)} .
$$

Compare the bounded operator on the right. A small norm error alone does not bound the mean of an unbounded observable. Since $H_0$ acts only on pairs and $h\Phi(T)=0$,

$$
 |W_c-W_r|\le b(2\alpha+\varepsilon)\varepsilon+v_*\varepsilon^2<1.34\times10^{-7}.
$$

For $A=(gU/2)^2/(2\pi)$, the [reference signs and slope](reservoir.md) give $W_r>5\times10^{-6} A$ at the low endpoint and $W_r<-10^{-5} A$ at the high endpoint, with $W_r'<-0.012 A$ throughout. Primes here denote gap derivatives. Thus $W_c$ has opposite signs at the two ends. It is continuous by bounded dependence on $\omega$. Any zero is within 0.00013 of the reference zero by the mean value theorem.

For uniqueness, write $\zeta=\partial_\omega\psi$. Its equation is $i\zeta'=B\zeta-\Pi\psi$, now with a spatial derivative. It vanishes before zero. On the portion $q\le T$ reached by the reference, successive bounds for its norm and spatial derivatives are

$$
 z_0=30>T\alpha,\quad z_1=0.92>Mz_0+\alpha,\quad
 z_2=0.031>Mz_1+M_1z_0+b_1,\quad
 z_3=0.0012>Mz_2+2M_1z_1+M_2z_0+b_2 .
$$

The gap derivative of the actual propagator over time $t$ has norm at most $t$ since the derivative of the generator is $-\Pi$. Differentiating Duhamel's formula gives

$$
 \|\partial_\omega(\Psi-\Phi)(T)\|
 \le T\varepsilon+\frac{8T}{27K^2}(c_3z_0+3c_2z_1+3c_1z_2+z_3)<\eta=0.027 .
$$

Expand the derivative of the energy difference, using $h\partial_\omega\Phi(T)=0$ and $\partial_\omega H_0=-\Pi$. Its absolute value is bounded by

$$
 2b[\eta(\alpha+\varepsilon)+z_0\varepsilon]+2\alpha\varepsilon+\varepsilon^2
 +2v_*\varepsilon\eta<0.000161 .
$$

Therefore $W_c'<-0.00086$ everywhere on the bracket. This proves uniqueness there without an assumption about the slope of the conditional mean.

## 4. The clock pays in energy spread

Let $R=|P_q|-K$. At the balancing gap the initial and final means of $R$ agree, so their squared means cancel when subtracting variances. Initially $\|R\Psi(0)\|^2\le c_1^2$. At the end drop a nonnegative residual square and move both powers of $R$ in the cross term onto the smooth reference state. This gives

$$
 \|R\Psi(T)\|^2\ge\|R\Phi(T)\|^2-2\varepsilon\|R^2\Phi(T)\|,\qquad
 \|R^2\Phi(T)\|\le c_2+2c_1 b\alpha+b^2\alpha<0.000275.
$$

The second estimate uses $\big| |p|-K\big|\le|p-K|$ in Fourier space and the free outgoing phases. Because $\chi$ is real,

$$
 \|R\Phi(T)\|^2=c_1^2+\langle H_0^2\rangle_\Phi-2K\langle |P_q|-P_q\rangle_\Phi .
$$

The last term in magnitude is at most $2K[2\cdot5^5/(6^6K^5)] C^2<2\times10^{-14}$ by maximizing $2(s-K)/s^6$ over $s\ge K$. For every gap the first panel of the [reference spectrum](reservoir.md) gives $\langle H_0^2\rangle_\Phi>0.0000174 P_r$ by integrating $(d-D)^2$ from 0 to 0.02. Hence

$$
 \operatorname{Var}_T(|P_q|)-\operatorname{Var}_0(|P_q|)
 >0.0000174 P_r-2\times10^{-14}-2\varepsilon(0.000275)>8\times10^{-9}.
$$

This one-sided argument does not need the actual wave function to be close in second derivative norm.

## 5. A second test for a changed clock

Project onto $0\le d\le0.005$ and a clock orthogonal to the clock state that would have evolved freely. This joint event has probability above $1.8\times10^{-7}$. It gives a bounded test independent of the variance comparison.

For the reference, test first against free translation. Each outgoing $d$ contributes a phase $e^{-ix(q-U)}$. The loss of squared overlap is $\mathbb E[1-\cos(x(q-r))]$ for independent $q,r$ distributed with the translated density $\chi^2$. Each of the intervals from 1/4 to 7/16 and 9/16 to 3/4 of the translated packet length has probability at least 0.075 since the density there is at least $0.4/L$. For points in opposite intervals the absolute phase lies between 0.37 and $\pi$, using $0.0076\le|x|<0.015601$. Both orderings together imply loss greater than 0.00075. The reference probability in the indicated gap range exceeds 0.00032 by the lower spectral bound of the timed example. Hence the reference joint norm exceeds 0.000489.

Replacing free translation with true free motion changes the normalized free state by less than $8Tc_3/(27K^2)<0.000011$ and the projector by at most twice that. Subtract this projector error and $\varepsilon$ from 0.000489 before squaring. This test and the downstream position test are distinct measurements.

[Arithmetic replay](autonomous.py) checks the numerical inequalities using rational bounds. No clock momentum grid is used. A static Hamiltonian removes prescribed switching but still requires a prepared clock and store. The high carrier momentum, long packet, narrow band and single internal excitation limit what follows for a plasma. A [shared clock calculation](sequence.md) treats repeated use on separate sites. The behavior after the specified readout remains open.

## Related work

[Woods and colleagues](https://arxiv.org/abs/1607.04591) study autonomous quantum control and clock disturbance. [Jacob and colleagues](https://arxiv.org/abs/2108.13369) identify conditions under which a moving particle acts as a work source. [Piccione and colleagues](https://arxiv.org/abs/2305.02746) study the effect of spatial spread on internal dynamics in an inhomogeneous potential. These works motivate tracking the control as part of the quantum system. The bounds here apply to the specified continuum, store and clock packet.
