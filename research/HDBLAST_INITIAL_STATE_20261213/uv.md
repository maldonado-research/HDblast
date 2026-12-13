# Which part of the Dirac energy grows with the momentum cutoff?

**An instantaneous vacuum at contact generally leaves two logarithmic terms in the later excitation energy.** One is set by the field and mass derivatives at the observation time. The other remembers how the initial state was prepared. These terms come from arbitrarily large momenta. They can be present even if the net impulse is zero.

This calculation concerns a **fixed prescribed history** as the canonical momentum cutoff changes. In a coupled shell calculation a change of cutoff may also change that history. The result below quantifies the high-momentum contribution on a common history.

## 1. Result and assumptions

Use conformal time $\eta$ on a finite interval $[0,T_*]$. At each position prescribe a spatially homogeneous impulse $F(\eta)\in\mathbb R^3$ and mass $m(\eta)>0$. Assume a uniform positive mass gap, $C^1$ histories and piecewise $C^3$ regularity with uniformly bounded histories, derivatives through order three on each piece, and a uniformly bounded number of pieces. Use one-sided derivatives at the temporal endpoints. Measurable dependence on position suffices for normalized volume averages $\langle\cdot\rangle$. A single region is included by dropping the brackets. For the shell convention $F(0)=0$, $F'$ is the local comoving electric vector and $m=\mu\alpha$.

For a fixed canonical momentum $p\in\mathbb R^3$ take four Hermitian $4\times4$ matrices satisfying $\{\Gamma_i,\Gamma_j\}=2\delta_{ij}I$. Write $\Gamma(u)=\sum_i\Gamma_i u_i$ and use the Euclidean four-vectors
$$
 h=(p+F,m),\qquad v=h'=(F',m'),\qquad
 H=\Gamma(h),\quad \omega=|h|,\quad A=H/\omega.
$$
The instantaneous positive and negative projectors are $P=(I+A)/2$ and $N=(I-A)/2$. Let $U$ solve $iU'=HU$ with $U(0)=I$, and put $C=U N_0 U^\dagger$, where subscripts 0 and $T$ denote evaluation at those times. This fills the two negative states at contact. The excitation energy used here includes the energy of both charges and both spins,
$$
 D_K(T)=\frac{q^2}{(2\pi)^3}\left\langle\int_{|p|\le K}
 2\omega_T\,\operatorname{tr}(P_T C_T)\,d^3p\right\rangle.
$$

Set
$$
 c_t=\frac{q^2}{8\pi^2}
 \left\langle \frac23 |F'_t|^2+(m'_t)^2\right\rangle .
$$
For every fixed $0<T\le T_*$ and reference momentum $p_0>0$,
$$
 \boxed{\displaystyle D_K(T)=(c_T+c_0)\log(K/p_0)
   +D_{\rm fin}(T;p_0)+O(K^{-1}).}
$$
The finite term is defined by this limit and depends on $p_0$. The error is uniform for $T$ bounded away from zero. For two orthogonal volume-normalized profiles with modal electric vector $y$, $\langle |F'|^2\rangle=|y|^2$. An initially magnetic launch has $y(0)=0$, yet $m'_0=\mu\alpha'_0$ can be nonzero during contraction.

## 2. A uniform large-momentum expansion

Put $r=|p|$, $n=p/r$, $e=(n,0)$, $v_\perp=v-e(e\cdot v)$, and $\Theta(t)=\int_0^t\omega\,d\eta$. Here perpendicular means orthogonal to the **canonical momentum direction** in four dimensions, so it retains the full mass derivative. We show
$$
 \boxed{\displaystyle
 2\omega_T\operatorname{tr}(P_T C_T)
 =\frac{|v_{T,\perp}|^2+|v_{0,\perp}|^2
       -2v_{T,\perp}\cdot v_{0,\perp}\cos(2\Theta(T))}{4r^3}
 +O(r^{-4}).}
$$
The remainder is uniform in direction, position and $0\le T\le T_*$. This uniformity includes the initial time, before integrating the oscillatory term in momentum.

Transport the eigenspaces with the [Kato parallel transport](https://doi.org/10.1143/JPSJ.5.435) equation
$$
 W'=G W,\qquad W(0)=I,\qquad G=[P',P].
$$
The generator is anti-Hermitian and off-diagonal between $P$ and $N$. Differentiating $P^2=P$ gives $[G,P]=P'$, hence $W^\dagger P W=P_0$ and $W^\dagger A W=A_0$. Remove also the dynamical phase by defining
$$
 Z=e^{i\Theta A_0} W^\dagger U,\qquad
 X=P_0 Z N_0,\quad Y=N_0 Z N_0,\quad B=P_0W^\dagger G WN_0 .
$$
Then
$$
 X'=-e^{2i\Theta} B Y,\qquad Y'=e^{-2i\Theta}B^\dagger X,
 \qquad X_0=0,\quad Y_0=N_0 .
$$
The population $\operatorname{tr}(P_T C_T)$ is exactly $\|X_T\|_{\rm HS}^2$, the squared Hilbert–Schmidt norm.

For sufficiently large $r$, $\omega\ge r/2$, $\omega-r=O(1)$ and $\omega',\omega''=O(1)$ on each smooth piece. Differentiating $h/\omega$ up to order three gives $O(r^{-1})$ for each positive derivative order. Thus $G,G',G''=O(r^{-1})$ and $W-I=O(r^{-1})$ on the finite interval. The same $O(r^{-1})$ estimate holds for $B,B',B''$ on each piece. The block $B$ is continuous across joins since $h'$ is continuous.

Unitarity first gives $X=O(r^{-1})$ by integrating its equation, and then $Y-N_0=O(r^{-2})$. Replacing $Y$ by $N_0$ in the integral for $X$ costs $O(r^{-3})$. Integrate the resulting oscillatory integral by parts twice. The first boundary terms at interior joins cancel by continuity. The derivative of $B/(2i\omega)$ is $O(r^{-2})$ on each piece, and dividing that derivative by $2i\omega$ gives a function and first derivative of order $O(r^{-3})$ there. Thus the second boundary terms, including jumps, and the remaining integral are all $O(r^{-3})$. In particular
$$
 X_T=-\left[\frac{e^{2i\Theta}B}{2i\omega}\right]_0^T+O(r^{-3})
 =\left[\frac{e^{2i\Theta}P_0W^\dagger\Gamma(v)WN_0}
                   {4i\omega^2}\right]_0^T+O(r^{-3}).
$$
The second equality uses $PGN=-PP'N=-P\Gamma(v)N/(2\omega)$.

Let $P_\infty=(I+\Gamma(e))/2$, $N_\infty=I-P_\infty$, and $L_\infty(u)=P_\infty\Gamma(u)N_\infty$. Replacing $W$ by $I$, $P_0,N_0$ by their limiting values and $\omega$ by $r$ in the prefactors changes the displayed amplitude by $O(r^{-3})$. Consequently
$$
 X_T=\frac{e^{2i\Theta(T)}L_\infty(v_T)-L_\infty(v_0)}{4i r^2}+O(r^{-3}).
$$
The Clifford relations give $\operatorname{tr}[L_\infty(u)^\dagger L_\infty(v)]=2u_\perp\cdot v_\perp$ for real four-vectors. Indeed $\Gamma(u_\perp)$ interchanges the two limiting eigenspaces, products of two generators have trace $4\delta_{ij}$, and odd products have trace zero by conjugation with the product of all four generators. Taking the squared norm and multiplying by $2\omega_T$ proves the expansion.

## 3. Radial integration and the contact limit

Since $\omega=r+n\cdot F+O(r^{-1})$ uniformly, one may replace $2\Theta(T)$ by $2rT+\tau(T,n)$, with $\tau=2\int_0^T n\cdot F\,d\eta$, at an additional energy error of order $O(r^{-4})$. After the radial measure $r^2dr$ this error has an absolutely integrable tail of order $O(K^{-1})$. For fixed $T>0$ integration by parts gives
$$
 \left|\int_K^\infty e^{2irT}\frac{dr}{r}\right|\le\frac{1}{KT}.
$$
The phase $\tau$ is independent of $r$. Thus the oscillatory part converges conditionally, with the stated uniformity away from contact. The angular mean of $|v_\perp|^2$ equals $2|F'|^2/3+(m')^2$. Combining $4\pi$ from the solid angle, $1/4$ from the mode energy and $q^2/(2\pi)^3$ from the measure gives Section 1.

**The contact limit depends on the order of limits.** At $T=0$ the instantaneous excitation energy vanishes for every $K$. At $T=d/K$ with $d>0$ fixed,
$$
 \lim_{K\to\infty}D_K(d/K)=
 2c_0\int_0^d\frac{1-\cos(2u)}{u}\,du .
$$
To see this, use the large-$r$ expansion from a fixed sufficiently large radius $R$. The absolutely integrable remainder tends to zero by dominated convergence, since both the exact energy and its leading expression vanish at contact. The bounded inner ball also contributes zero in the limit. Replacing $v_T$ by $v_0$ and $\tau$ by zero costs $O(T\log K)$ for this joint limit. Substitute $u=rT$ in the remaining integral.

There is a corresponding small-$T$ formula for the fixed-time finite part,
$$
 D_{\rm fin}(T;p_0)=2c_0\,[\gamma_{\rm E}+\log(2p_0T)]+o(1)
 \qquad (T\downarrow0),
$$
where $\gamma_{\rm E}$ is Euler's constant. The inner ball and absolutely integrable remainder again tend to zero. In the tail use
$\int_R^\infty\cos(2rT)\,dr/r=-\gamma_{\rm E}-\log(2RT)+o(1)$
and boundedness of $\int_R^\infty\sin(2rT)\,dr/r$ from the [cosine and sine integrals](https://dlmf.nist.gov/6.2#ii). Changes of order $O(T)$ in the numerator and phase now cost $O(T(1+|\log T|))$. The nonoscillatory contribution after subtraction is $(c_T+c_0)\log(p_0/R)$, giving the displayed formula.

## 4. Preparing the initial state

A different initial projector cancels the leading initial amplitude. On the initial negative space use the graph into the positive space defined by
$$
 J_0=\frac{P_0\Gamma(v_0)N_0}{4i\omega_0^2},\qquad
 S_0=(N_0+J_0)(I+J_0^\dagger J_0)^{-1/2}N_0 .
$$
The isometry from the negative space has $S_0^\dagger S_0=N_0$. Fill its range, so $C=US_0 S_0^\dagger U^\dagger$. The same block equations now use $P_0 Z S_0,N_0 Z S_0$ with initial values $J_0+O(r^{-6}),N_0+O(r^{-4})$. The initial $J_0$ cancels the lower boundary of the amplitude formula. An $O(r^{-3})$ change to this graph at large $r$ also leaves the leading result intact. Only the final squared term survives at order $r^{-3}$ in the mode energy, giving
$$
 D_K^{\rm prep}(T)=c_T\log(K/p_0)+D_{\rm fin}^{\rm prep}(T;p_0)+O(K^{-1})
$$
uniformly through $T=0$. The prepared state itself has nonzero initial excitation when $v_0\ne0$, with the corresponding initial logarithm. This changes the initial data of any coupled energy budget. When $v_0=v_T=0$, the instantaneous prescription already gives amplitude $O(r^{-3})$ and energy tail $O(K^{-2})$ after radial integration.

## 5. Scope of the subtraction

These formulas identify a logarithm for one regulated energy and a specified initial projector. They leave a scale choice and finite terms. A time derivative can multiply the oscillatory remainder by a power of momentum, so convergence of the energy after subtraction alone gives no convergence statement for the instantaneous current. A coupled continuum model would also have to control the projected current, mass derivative, energy balance and dependence of the histories on the regulator. No claim of a renormalized stress tensor, cutoff-free shell evolution or observable particle yield during a changing field follows here.
