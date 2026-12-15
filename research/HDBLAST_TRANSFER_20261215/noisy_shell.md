# Dephasing with all the momentum channels present

[Projected calculation](dephasing.md) · [Momentum model](shell.md) · [Weak scattering](slow.md) · [Exact checks](noisy_shell.py)

For the two prepared donors in [the finite box](shell.md), allow complete dephasing of individual occupation states at rate one **per unit exposure**. Use model F with $m=8$, $0<\gamma\le10^{-8}$ and compare scattering strength $\kappa=\sqrt8$ to zero. Choose a finished pulse with final exposure uniformly distributed on $[0,100]$. The mean daughter energy increases by **more than 8.5% of the initial donor energy** with scattering. In either run the sum of the magnitudes of the mean energy exchanges due to switching and dephasing is below $1.9\times10^{-9}$ of that initial energy.

This is an ensemble comparison at the same prescribed noise strength. The pulse durations are extremely long, and the dephasing rate in physical time goes to zero with the coupling. A fixed physical rate has different consequences.

## 1. Coupling the two noisy evolutions

Keep the [full Hamiltonian](shell.md) $H=H_0+\gamma g(t)V$, $g(t)=\sin^2(\pi t/T)$ on $[0,T]$, $a_m=2/\sqrt m$, $dx=\gamma a_m g(t)dt$ and exposure $x(t)=\int_0^t\gamma a_m g(s)ds$ with final value $x=\gamma a_m T/2$. With $\mathcal D$ the diagonal projection in the occupation basis, add $\nu\dot x(\mathcal D\rho-\rho)$ to the von Neumann equation. This damps each off-diagonal entry at the same rate. States with equal free energies are still distinguished.

Use Poisson events of intensity $\nu\,dx$. At each event multiply each occupation basis vector by an independent fair random sign. The averaged conjugation is exactly $\mathcal D$. Use the same events and signs in the full and resonant evolutions. The signs preserve the matched subspace $P$ and its complement.

Work relative to the input energy $2E$. As in [the one-step estimate](shell.md), let
$$
 D=H_0-2E,\quad K=PVP,\quad R=D^+(1-P)VP,\quad
 DR=(1-P)VP,\quad \|R\|\le m^2 B/6,\qquad B=2+3\kappa/2\ge\|V\| .
$$
For a fixed jump history let $U(T,t)$ propagate the full system from $t$ to $T$ and $u(t)$ be the projected unit vector evolving under $\gamma gK$ with the same jumps. The pathwise norm difference is bounded by the norm of $\gamma\int g(t)U(T,t)DRu(t)dt$. Indeed, jumps cancel in the product $U(T,t)u(t)$. In integrating by parts with $R$ inserted, a jump $J$ instead contributes $JR-RJ$, of norm at most $2\|R\|$. Between jumps, differentiating $U(T,t)Ru(t)$ gives $iU(T,t)[DR+\gamma g(VR-RK)]u(t)$. Using $\int|g'|=2$ and $\gamma\int g^2=3x/(4a_m)$ gives the bound
$$
 \eta=\gamma\left[(2+2Z)\|R\|+
 \frac{3x}{4a_m}\big(\|VR\|+\|RK\|\big)\right],
 \qquad Z=\sum_j g(t_j).
$$
The same bound holds up to any earlier time, since $g(t)+\int_0^t|g'|\le2$.

The Poisson mean of $Z$ is $3\nu x/4$ and its variance is $5\nu x/8$, by integration of $g$ and $g^2$ against the intensity. With $C=\gamma m^2 B/6$ and $\|K\|\le B$, put
$$
 e=C\left(2+\frac{3xB}{2a_m}+\frac32\nu x\right),\qquad
 e_2=e^2+\tfrac52 C^2\nu x .
$$
Then $\mathbb E\eta\le e$ and $\mathbb E\eta^2\le e_2$. The variance term matters when bounding energy outside $P$.

## 2. Energy comparison and exchanges

Let $O$ be daughter energy divided by $2E$. It is diagonal, $0\le O<14$, and $POP$ has spectrum in $[0,1]$. The error for $POP$ is at most $e$ by the trace distance of the paired pure states and averaging. The full state contributes between zero and $14e_2$ outside $P$. Thus for the difference of two runs, each obeying the same upper bounds, the error is at most $2e+14e_2$.

For the announced parameters take $B<7$, $a_m>0.7$, $\nu=1$, $x\le100$. The [projected Poisson calculation](dephasing.md) gives a mean gain of at least $0.0875$ under uniform sampling of final exposure on $[0,100]$. The [arithmetic check](noisy_shell.py) independently verifies the two Poisson equations in the state order $0,A,B,AB,(d)$ and the bounds on their endpoint corrections. The unrounded error estimates give
$$
 e<0.001234,\qquad e_2<1.522\times10^{-6},\qquad
 0.0875-2e-14e_2>0.085 .
$$

The mean exchanges into the system are
$$
 W_g=\gamma\int_0^T g'\langle V\rangle\,dt,\qquad
 W_{\mathcal D}=-\nu\gamma\int_0^T g(t)\langle V\rangle\dot x(t)\,dt,\qquad
 W_g+W_{\mathcal D}=\langle H_0\rangle_T-2E .
$$
Indeed $\mathcal D H_0=H_0$ and $\mathcal D V=0$. The projected ensemble has $d\langle K\rangle/dx=-\nu\langle K\rangle$ and starts at zero. Thus $|\langle V\rangle|\le 2Be$ uniformly by the prefix comparison. Consequently
$$
 \frac{|W_g|+|W_{\mathcal D}|}{2E}
 \le \frac{2Be\gamma}{2E}(2+3\nu x/4)<1.9\times10^{-9}
$$
using $2E>7$. This controls the signed ensemble means separately. It does not bound the absolute work along individual random paths or the cost of producing the noise.

## 3. The crossover as the box grows

For fixed $\kappa,\nu>0$ the path estimate improves to $\sqrt{\mathbb E\eta^2}=O(\gamma m(1+x))$. Here is the needed refinement.

* Split $R$ into conversion and scattering parts. For each possible donor conversion out of $P$, the squared column norm is bounded by $\sum_{j\ne0}(4/m)(m/j)^2$ by the [decay gap](shell.md). Two donors can convert from the initial state and one from either singly converted state. These four sets of outgoing links are distinct. Thus $\|R_{\rm conv}\|\le\|R_{\rm conv}\|_{\rm HS}\le4\pi\sqrt{m/3}$.
* In F each of the two scattering columns has sum of absolute entries at most $\sum_{j\ne0}\kappa m/(3j^2)=\kappa m\pi^2/9$. The numerator is at most $2\kappa/m$ and the gap at least $6(j/m)^2$ on $|j/m|\le3/2$. On each individual output basis vector, $V$ has norm at most $\sqrt{8+\kappa^2}/\sqrt m$ for two ordinary fermions, or $3\kappa/\sqrt m$ for two redirected fermions. The former allows two recombinations of amplitude at most $2/\sqrt m$ and a scattering vector of norm at most $\kappa/\sqrt m$. The latter uses the narrow peak four and the wide sum $9m/4$. Thus $\|VR_{\rm scat}\|=O(\sqrt m)$. In B the only scattering column has norm at most $\kappa/\sqrt m$ by its unit gap.
* Therefore $\|R\|=O(m)$, $\|VR\|=O(\sqrt m)$ and also $\|RK\|=O(\sqrt m)$ since $\|K\|\le4/\sqrt m+2\kappa/m$. Substitution with the two moments of $Z$ proves the refinement.

In F take $\ell=\kappa/\sqrt m$, $\ell^2x\to\tau\in(0,\infty)$ and $\gamma=o(m^{-2})$. Then the full energy gain relative to zero scattering has the [projected limit](slow.md). Writing $c_\nu=5(\nu^2+2)/(2\nu(\nu^2+4))$, the terminal and uniform-exposure mean gains respectively tend to
$$
 \frac{1-e^{-c_\nu\tau}}{10},\qquad
 \frac1{10}\left[1-\frac{1-e^{-c_\nu\tau}}{c_\nu\tau}\right] .
$$
The error is uniform up to the largest exposure. In B the gain tends to zero. The number of incoming donors remains two, so their density vanishes.

## 4. A fixed rate in physical time

Instead use $r(\mathcal D\rho-\rho)$ with constant $r>0$. The off-diagonal part starts at zero and its Hilbert–Schmidt norm is at most $2\gamma B/r$. Indeed it has free unitary motion, damping $r$ and a driving commutator bounded by $2\gamma gB\|\rho\|_{\rm HS}\le2\gamma B$. Only this off-diagonal part changes the initial population. The commutator of $V$ with the initial rank-one projector has Hilbert–Schmidt norm at most $2B$. Integration therefore bounds the probability outside the initial state by
$$
 \frac{4\gamma B^2 x}{r a_m}.
$$
This vanishes at fixed $m,x,r$ as $\gamma\to0$. The [longer-time estimate](kinetic.md) treats a different scale.

Run `python3 -I -B noisy_shell.py` with the Python standard library.
