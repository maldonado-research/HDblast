# How recoil lets a passing particle leave an internal bound state

The particle comes in from the left and can carry energy away in either direction. Its change in kinetic energy permits a permanent internal excitation even with a static Hamiltonian. In this contact model a single incident beam can deposit at most half its probability in **all** excited channels combined. A second factor determines how much of a bound excitation is visible on the donors.

## The contact and its domain

Use the one-excitation space $\mathcal K$ and Hamiltonian $H_h$ of the [threshold calculation](threshold.md), including its critical coupling $g^2=ad$, $a=.48$, $d=1/8$, and $0\le h\le .0025$. Add an orthogonal internal vacuum $V$ of energy zero. On $L^2(\mathbb R_x;\mathbb C V\oplus\mathcal K)$ set

$$
 B=0\oplus(\Omega+H_h),\qquad \Omega=1,\qquad
 G=\lambda(|V\rangle\langle D_-|+|D_-\rangle\langle V|),\qquad
 \mathcal H=-\partial_x^2+B+\delta(x)G.
$$

Here $D_-=(D_1-D_2)/\sqrt2$ and $\lambda$ is a fixed real number. We use $V$ here for the vacuum and $K$ below for a wave number, replacing the internal notation of the threshold note. The delta interaction is defined by the form on $H^1$ with contact term $\langle\psi(0),G\psi(0)\rangle$. The trace inequality $\|\psi(0)\|^2\le \varepsilon\|\psi'\|^2+C_\varepsilon\|\psi\|^2$ makes this form closed and bounded below. Integration by parts gives a self-adjoint operator with $H^2$ regularity on each half-line, continuity at zero, and

$$
 \psi'(0+)-\psi'(0-)=G\psi(0).
$$

The vacuum labels an internal state. The passing particle is present in every channel. The fixed contact can absorb momentum, so translation invariance and conservation of the particle's momentum are absent.

Take total energies $E\in I=[2.24,2.26]$. Since $\|H_h-a\|\le a+g<.725$, every channel is open with $E-B\ge .035$. Define the positive wave numbers

$$
 k=\sqrt E,\qquad Q=\sqrt{E-\Omega-H_h},\qquad K=k\oplus Q .
$$

All inverse powers used below are bounded uniformly in $E,h$. In particular the internal atom at energy zero, when present, has strictly positive **source** velocity.

## Matching and inverse transitions

At fixed $E$ write the wave on the left as

$$
 (4\pi K)^{-1/2}(e^{iKx}a_L+e^{-iKx}b_L)
$$

and on the right as $(4\pi K)^{-1/2}(e^{-iKx}a_R+e^{iKx}b_R)$. The vectors $a_L,a_R$ are incoming and $b_L,b_R$ outgoing. This normalization uses speed $2K$. Continuity sets $c=a_L+b_L=a_R+b_R$. The derivative jump gives

$$
 c=(1+iM)^{-1}(a_L+a_R),\qquad
 M=\tfrac12K^{-1/2}GK^{-1/2}.
$$

On the spatial sum and difference of the inputs the scattering matrix acts by $(1-iM)(1+iM)^{-1}$ and $-I$, respectively. Both are unitary because $M=M^*$. The spatial difference has zero contact amplitude.

Let $\rho_h$ be the full spectral probability measure of $H_h$ at $D_-$, including every atom. Write

$$
 q_E(e)=\sqrt{E-\Omega-e},\quad
 N_h(E)=\langle D_-,Q^{-1}D_-\rangle=\int\frac{d\rho_h(e)}{q_E(e)},
 \qquad u_E=Q^{-1/2}D_-/\sqrt{N_h(E)}.
$$

Only $V$ and the unit vector $u_E$ are coupled by $M$. In this basis $M$ has zero diagonal and real off-diagonal $\eta=\lambda\sqrt{N_h(E)}/(2\sqrt{k})$. Put $r=\eta^2$. For $a_L=V,\ a_R=0$, the vacuum transmission, vacuum reflection and excited amplitude on **each** side are

$$
 t_h(E)=\frac1{1+r},\qquad t_h(E)-1=\frac{-r}{1+r},
 \qquad \chi_E=-i\eta\,t_h(E)u_E .
$$

Incidence of $u_E$ from either side gives the same amplitude $-i\eta t_h(E)$ into each outgoing vacuum direction. An arbitrary incident excited vector contributes through its projection onto $u_E$. Orthogonal combinations pass through without conversion. This inverse transition uses a source particle as well as an internal excitation.

## Probabilities and energy balance

Sum the two directions. The excited probability measure and total excited probability at energy $E$ are

$$
 dP_E(e)=\frac{\lambda^2 |t_h(E)|^2}{2k\,q_E(e)}d\rho_h(e),\qquad
 P_{\rm ex}(E)=\frac{2r}{(1+r)^2}\le\frac12.
$$

The vacuum contributes $(1+r^2)/(1+r)^2$, giving total probability one. The upper bound is attained at $r=1$ at a fixed energy. A packet with normalized energy amplitude $f\in L^2(I,dE)$ averages these measures against $|f(E)|^2dE$. Its excitation probability is strictly below one half because for fixed nonzero $\lambda$, both $N_h(E)$ and $1/k$ decrease strictly with $E$. For an excited outcome of internal energy $e$, the outgoing source kinetic energy is $q_E(e)^2=E-\Omega-e$. Hence at each $E$

$$
 E[1-P_{\rm ex}(E)]+\int q_E(e)^2\,dP_E(e)
 +\int(\Omega+e)\,dP_E(e)=E .
$$

The last term is the energy deposited in the excited system. Binding can reduce it. Both the constant offset and the interaction energy inside $H_h$ enter this balance.

## Why the stationary formulas give packet currents

Integrate the matched waves for unit vacuum incidence against $e^{-itE}f(E)dE$. In the spectral representation of $B$, changing variables to each signed source momentum $p$ uses $dE=2|p|\,d|p|$. With the unitary spatial Fourier transform this turns each full-line traveling wave into a packet with norm squared equal to its energy-integrated squared amplitude. The argument includes discrete and continuous internal energies. The momenta are bounded, so these packets are in $H^2$ in space. Restricting to the proper half-lines and applying the matching equations gives an element of the contact domain. Differentiation in time gives the Schrödinger equation there.

For smooth $f$ supported inside $I$, each traveling term vanishes in norm on the wrong half-line as $t\to\pm\infty$, uniformly in $h$. In each spectral variable the phase is $\pm q_E(e)x-tE$ or $\pm kx-tE$. On the wrong half-line its energy derivative has magnitude at least $c(|x|+|t|)$ for a uniform $c>0$. Higher phase derivatives are $O(|x|)$. The energy derivatives of the amplitudes are uniformly bounded because of the common gap in $E-B$ and $\rho_h(\mathbb R)=1$. Repeated integration by parts bounds the norm at $x$ by $C_n(|x|+|t|)^{-n}$ for large $|t|$. Squaring and integrating proves the claim. Thus the exact solution approaches the free incident packet at negative times and the free outgoing packets at positive times. The full-line norm bounds and density extend both statements uniformly in $h$ to each fixed $f\in L^2(I)$. This construction requires no assumption that all states of the contact Hamiltonian scatter.

For inverse transitions the same matching construction works for arbitrary square-integrable input vectors depending on energy. At fixed $h$ each resulting full-line wave has signed momenta separated from zero. Approximate its momentum amplitude by finite sums of smooth compactly supported functions of that momentum sign times fixed internal vectors. The free internal evolution is unitary, and integration by parts in momentum on the spatial factor gives the same vanishing wrong-side norm. This proves the scattering interpretation in both directions.

At each fixed section the wave and its one-sided spatial derivative lie in $L^2(dt)$ by Plancherel, since $K$ and $K^{-1}$ are uniformly bounded. The current $2\,\mathrm{Im}\langle\psi,\partial_x\psi\rangle$, with inner product linear in the second argument, is therefore absolutely integrable in time. For the stated vacuum input its time integral is the right-moving squared amplitude minus the left-moving squared amplitude, integrated against $|f|^2dE$. At equal energy the cross terms cancel by self-adjointness of $K$. This also works after projection onto any reducing subspace of $B$. Total current agrees on the two faces since $\langle\psi(0),G\psi(0)\rangle$ is real.

## Which part remains on the donors?

The free outgoing excitation generally depends on the source momentum. Extend $f$ by zero outside $I$ and put

$$
 b_h(E)=-\frac{i\lambda}{2E^{1/4}}t_h(E) f(E)
 \quad(E\in I),\qquad b_h(E)=0\quad(E\notin I).
$$

In the cyclic spectral representation $D_-\mapsto1$ in $L^2(d\rho_h)$, the outgoing excited Fourier amplitude at either sign of $p$ is

$$
 \widehat\Phi_h(p,e)=\sqrt2\,b_h(p^2+\Omega+e).
$$

Indeed the change of normalization multiplies $\chi_E f(E)$ by $\sqrt{2|p|}$ and cancels its inverse square root of $q_E(e)$. Evaluation at an atom is understood for almost every $p$, using the same change of variables.

At the specified coupling only one internal eigenstate is accessible from $D_-$. Write $e_b$ for its energy, $m_b$ for its mass in $\rho_h$, and $Z_b$ for its donor probability when normalized. In the notation of [threshold.md](threshold.md),

| Case | $e_b$ | $m_b$ | $Z_b$ |
|---|---:|---:|---:|
| $h=0$ | $0$ | $1/A$ | $1/A$ |
| $h>0$ | $-y$ | $Zq^2/(1+q^2)$ | $Z$ |

Here $q$ in the table is the odd-to-even donor ratio. At symmetry the negative pole is even and has zero incident overlap. Let $P_D(\infty)$ denote the long-time limit of the probability of finding either donor excited, integrated over the particle position. The asymptotic probability in the whole internal bound state and the late probability on the two donors are

$$
 P_{\rm bound}=\int_I |f(E)|^2
 \frac{\lambda^2|t_h(E)|^2m_b}{2\sqrt E\,q_E(e_b)}\,dE,
 \qquad
 P_D(\infty)=Z_b P_{\rm bound}.
$$

To prove the second formula, use the free outgoing asymptote. At almost every source momentum the continuous internal component has absolutely continuous spectral measure by the threshold calculation. Its projection after evolution onto either donor tends to zero by the Riemann–Lebesgue lemma, since each mixed spectral measure has an integrable density by spectral Cauchy–Schwarz. The squared fiber norm gives an integrable majorant in $p$. The sole accessible atom evolves by a phase, so its donor probability has an ordinary limit after integration. No time average is needed. The same decay holds for each finite set of lattice sites in the continuous part. In fact the internal coupling is finite rank, so the trace-class scattering theorem of Kato and Rosenblum identifies that part with an outgoing free lattice packet. The uncoupled donors have no absolutely continuous subspace.

Thus $(1-Z_b)P_{\rm bound}$ remains in the lattice part of the internal eigenstate. Only $P_{\rm ex}-P_{\rm bound}$, with $P_{\rm ex}$ averaged over the packet, belongs to the freely dispersing pair channel. The source escapes in either case.

## What finite lattices can check

For finite contact measures with the same spectral enclosure and moments through degree $n$ matching $\rho_h$, put $z=E-\Omega-a\ge.76$ and $u=.725/.76<1$. Expand $[z-(e-a)]^{-1/2}$ in powers of $(e-a)/z$. The binomial coefficients have magnitude at most one, so the error in $N_h(E)$ between the two measures is at most

$$
 \frac{2}{\sqrt{.76}}\frac{u^{n+1}}{1-u}.
$$

Local finite boxes match any fixed number of moments once paths of that length from the donor contacts cannot reach a modified bond. This proves convergence of the vacuum and total excitation currents for fixed $\lambda$. An extra energy factor in the deposited energy uses one fewer matched moment. These smooth estimates do not separate an atom from a narrow resonance. A finite lattice has recurrences, and the infinite-lattice late donor limit requires the spectral argument above.
