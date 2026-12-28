# A finite quantum sector with energy exchange

[Exact arithmetic tests](feedback.py) · [Classical receiver](action.md)

## Model and subtraction

Put **one** real conformally coupled spectator field on the common round wall and keep complete scalar harmonic multiplets on the unit three-sphere. Degree $n-1$ gives eigenvalue $n^2-1$ and multiplicity $n^2$, with $1\le n\le N_c$. The cutoff is fixed in mode number. Use conformal time $d\eta=d\tau/R$. The rescaled field $q=R\chi$ has a unit curvature contribution to its squared frequency after removal of the conformal boundary term. Give it a trace-dependent mass squared
$$
 F=g^2[|\Phi|^2/\phi_c^2-1]_+^3,\qquad
 V=R^2F,\qquad \omega_n^2=n^2+V,
$$
where $[x]_+=\max(x,0)$ and $\phi_c>0$. The round trace has spatially constant norm. An initially rotationally invariant vacuum retains equal covariances within each multiplet. This preserves the homogeneous stress used by the junction.

For each real oscillator use the conformal Hamiltonian
$$
 H_n=\tfrac12(\pi_n^2+\omega_n^2 q_n^2)-\omega_n/2,\qquad
 E=\sum_n n^2\langle H_n\rangle,\qquad
 \Delta=\sum_n n^2\left(\langle q_n^2\rangle-\frac1{2\omega_n}\right).
$$
Subtracting the instantaneous ground energy is a choice of finite reduced Hamiltonian. It changes the force on the trace and the work on the radius. The state still evolves unitarily without a reset at each instant. No continuum renormalization, trace anomaly or covariant ultraviolet completion is assumed. A different finite potential of $R,\Phi$ needs its own pressure and force.

## Work, pressure and recoil

Let $\xi>0$ include normalization per solid angle and the conversion to the gravitational units of the common wall. Count it once for the whole multiplet sum. A prime below denotes $d/d\eta$ and a dot denotes $d/d\tau$. The proper energy per solid angle is $\xi E/R$. At fixed state and fixed canonical coordinates, $\partial_V E=\Delta/2$. This also gives $\dot E=\Delta\dot V/2$ along the unitary evolution since the Hamiltonian commutes with itself. Since $\partial_R V|_\Phi=2V/R$, the pressure from $-\partial_{R^3}(\xi E/R)$ is
$$
 \rho_q=\frac{\xi E}{R^4},\qquad
 p_q=\frac{\xi(E-V\Delta)}{3R^4},\qquad
 \dot\rho_q+3k(\rho_q+p_q)=\frac{\xi}{2R^2}\Delta\,\partial_\Phi F\cdot v .
$$
The common trace momentum from the two faces is $2ZR^3v$. Differentiating the same proper energy gives the trace equation
$$
 \dot v_j=\frac{S_j-v_j}{Z}-3kv_j-\Omega_j^2\Phi_j
 -\frac{\xi}{4ZR^2}\Delta\,\partial_{\Phi_j} F,
 \qquad \partial_\Phi F=\frac{6g^2}{\phi_c^2}[|\Phi|^2/\phi_c^2-1]_+^2\Phi .
$$
The last term times $2Zv$ cancels the quantum source exactly. The force is radial in field space and exerts zero copy-rotation torque. In the junction and surface energy equation replace the matter terms by $\rho+\rho_q,p+p_q$. The original single-face bulk flux and normal pressure still come from the bulk scalar. Adding another loss term for created quanta would count the transfer twice. These equations describe feedback through expectation values. They omit stress fluctuations and scattering.

## Mode variables and checks

For one mode write $f$ for its normalized complex solution, with $\langle q^2\rangle=|f|^2$ and $\langle\pi^2\rangle=|f'|^2$ for an initial vacuum. Define
$$
 \sqrt{2n}f=a+b,\quad \sqrt{2n}f'=-in(a-b),\quad |a|^2-|b|^2=1,\quad z=b/a.
$$
The wave equation implies $a'=-ina-iV(a+b)/(2n)$ and $b'=inb+iV(a+b)/(2n)$. Thus
$$
 z'=2inz+iV(1+z)^2/(2n),\qquad
 (1-|z|^2)'=-(V/n)\operatorname{Im}(z)(1-|z|^2).
$$
Start at $z=0$ when $V=0$. Exact normalized states stay inside the unit disk. Numerical excursions outside it invalidate this parametrization. For $d=1-|z|^2$,
$$
 N_n=\frac{|(\omega_n-n)+(\omega_n+n)z|^2}{4\omega_n n d},\quad
 E=\sum_n n^2\omega_n N_n,\qquad
 \Delta=\sum_n\frac n2\left[\frac{2(\operatorname{Re}z+|z|^2)}{d}+\frac{V}{\omega_n(\omega_n+n)}\right].
$$
Use $\omega_n-n=V/(\omega_n+n)$ near zero coupling. A separate covariance formulation with $Q=|f|^2$, $P=|f'|^2$ and $C=\operatorname{Re}(\bar f f')$ obeys $Q'=2C$, $P'=-2\omega_n^2 C$, $C'=P-\omega_n^2Q$ and $QP-C^2=1/4$. Here $P$ denotes an oscillator variance. It is unrelated to bulk normal stress.

## Why an occupation spectrum alone is insufficient

In the instantaneous basis $\alpha=(\omega_n f+if')/\sqrt{2\omega_n}$, $\beta=(\omega_n f-if')/\sqrt{2\omega_n}$, one has $N_n=|\beta|^2$ and
$$
 \omega_n\left(Q-\frac1{2\omega_n}\right)
 =N_n+\operatorname{Re}(\alpha\bar\beta),\qquad
 |\operatorname{Re}(\alpha\bar\beta)|\le\sqrt{N_n(N_n+1)} .
$$
The interference term can dominate the pressure and the force near the vacuum. For example take $n=3$, $\omega_n=4$, $\alpha=401/399$ and $\beta=\pm40/399$. The two states have the same positive energy. Their contributions have $p_q/\rho_q=(9\mp7\cdot401/40)/48$, below $-1$ and above $1$ respectively. These are allowed instantaneous states of the subtracted oscillator and need not occur in the simulated histories. Positivity of $E$ alone cannot justify a matter energy condition. In a decoupled interval $F=0$, the quantum component has $p_q=\rho_q/3$ and constant $E$ even in a pure squeezed state. This radiation equation of state supplies no evidence of thermal equilibrium.
