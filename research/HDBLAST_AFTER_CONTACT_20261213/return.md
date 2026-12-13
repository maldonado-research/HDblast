# Can a pulse undo every excitation?

**No nontrivial finite electric pulse can return the entire occupied vacuum to the vacuum over a continuum of momenta in the constant-mass local model.** This includes pulses whose integral is zero and pulses whose direction rotates. Individual momenta can have exact cancellations. No numerical lower bound for an arbitrary pulse is implied. See [a short pulse](short.md) for a quantitative example.

This supplements the [earlier impulse bound](../HDBLAST_PAIR_SOURCE_20261213/scattering.md), which becomes zero when the impulse returns to zero. The distinction between suppression at selected momenta and a nonzero total yield is familiar in QED. See [Schubert's review](https://arxiv.org/html/2406.13135v1) and [the study of solitonic fields](https://arxiv.org/html/2205.15946v2). We give a finite-interval argument for a continuum of canonical momenta, including a test for unequal endpoint masses and for prepared initial data. We make no claim of priority.

## 1. The precise statement

Use four Hermitian Dirac matrices $\Gamma_j$ with $\{\Gamma_i,\Gamma_j\}=2\delta_{ij}I$ and $\beta=\Gamma_4$. At one spatial site let
$$
 H_p(t)=\Gamma\cdot(p+A(t),m(t)),\qquad
 w_p(t)=\sqrt{|p+A(t)|^2+m(t)^2},\qquad
 N_p(t)=\tfrac12(I-H_p(t)/w_p(t)).
$$
Time $t$ here is the argument of the Dirac equation, corresponding to conformal time on the shell. The electric field in scaled units is $A'$. Let $A,m$ be absolutely continuous on $[0,T]$, $T>0$, with $A(0)=0$ and $m>0$. At each momentum evolve $iU'=H_pU$, $U(0)=I$. The same history is used for all momenta. At fixed finite cutoff it may have been determined by a coupled calculation.

Starting with both negative levels occupied, $C_0=N_p(0)$, put $C_T=U(T)C_0U(T)^\dagger$. Define
$$
 f(p)=\operatorname{tr}[(I-N_p(T))C_T],\qquad
 D_K=\frac{q^2}{(2\pi)^3}\int_{|p|<K}2w_p(T) f(p)\,d^3p,\qquad q\ne0 .
$$

* If $A(T)\ne0$ or $m(T)\ne m(0)$, then $D_K>0$ for every $K>0$.
* If $m$ is constant, $D_K=0$ for any one $K>0$ implies $A(t)=0$ everywhere. The converse follows by free evolution.
* The unequal-endpoint result extends to the contact preparations below. The preparation can already have $D_K>0$ at contact. In that case positivity at the end is a statement about instantaneous occupation alone.

There is no propagation between sites, spatial momentum mixing, magnetic deflection, collision term or random phase assumption. A finite **grid** of momenta cannot replace an open ball in the proof.

## 2. Different endpoints cannot agree exactly

The trace $f$ is a sum of squares. For real $p$ it vanishes exactly when the two rank-two projectors $C_T$ and $N_p(T)$ coincide. If $D_K=0$, continuity gives equality throughout the open ball. For a unit vector $n$, restrict to $p=kn$. The propagator at $T$ and its inverse are entire functions of the complex variable $k$ by the time-ordered series and $\det U=1$ (the generator is traceless). Analytic continuation concerns the same fixed history. No new momenta are inserted into the coupled equations.

For vacuum data the projector equality implies
$$
 U H_p(0) U^{-1}=\frac{w_p(0)}{w_p(T)}H_p(T).
$$
Write $m_0=m(0)$ and $m_T=m(T)$. Choose $n$ along $A(T)$, arbitrary if it is zero, and put $a=|A(T)|$. Taking the trace against $\beta/(4m_T)$ gives an entire function $b(k)$ with
$$
 b(k)^2[(k+a)^2+m_T^2]=k^2+m_0^2 .
$$
The identity on a real interval holds everywhere. Substitution of $k=-a+i m_T$ forces $a=0$ and $m_T=m_0$.

### Prepared shell data

It suffices that at small real $|k|$ the initial projector extends meromorphically to the surface $w^2=k^2+m_0^2$. For the [original graph](../HDBLAST_INITIAL_STATE_20261213/contact.md), below $R$ the slope is $J=P_0\Gamma(v_0)N_0/(4iw^2)$ with $P_0=I-N_0$. The [oscillation preparation](match.md) adds electric terms rational in $w$ on each line, since $\Omega^2/(\Omega^2-\nu_n^2)=4w^2/(4w^2-\nu_n^2)$. All contact parameters are fixed. Use
$$
 C_0=(N_0+J)(I+J^\dagger J)^{-1}(N_0+J^\dagger).
$$
To continue the adjoint, first write it algebraically for real momentum, reversing factors and conjugating the constant coefficients. Continue $k,w$ as variables in that expression. Matrix inversion is meromorphic because its determinant is nonzero on the original interval.

Now $\operatorname{tr}[\beta U(I-2C_0)U^{-1}]/(4m_T)$ is meromorphic on the connected surface. If $D_K=0$, its square must equal $1/[(k+a)^2+m_T^2]$. Unless $a=0$ and $m_T=m_0$, the latter has a simple pole over $-a+i m_T$ away from the branch points. A meromorphic square cannot have a simple pole. Only the low-momentum part of the preparation was used.

In particular the [contracting shell](../HDBLAST_INITIAL_STATE_20261213/logshell.md) has $m=\mu\alpha$ with $H<0$, hence $m_T<m_0$ at every positive time in the interval of that estimate. The raw $D_K$ cannot be exactly zero there. This does **not** show that it has increased, bound the subtracted energy, separate mass work from electric work or establish a surviving population after expansion.

## 3. Identical endpoints and constant positive mass

Assume $A(T)=0$, $m(t)=m>0$, and vacuum initial data. Suppose $D_K=0$. The commutator $[U(T),H_p(0)]$ vanishes on the real interval $|k|<K$ and hence for every complex $k$. The following argument holds for each direction $n$.

### A determinant on the two energy branches

Parameterize the two branches by $z\in\mathbb C\setminus\{0\}$,
$$
 k=\tfrac m2(z-z^{-1}),\qquad w=\tfrac m2(z+z^{-1}),\qquad
 P=\tfrac12(I+H_p(0)/w),\qquad
 d(z)=\det(I-P+U(T)P).
$$
Away from $z=\pm i$ this determinant restricts $U$ to the positive branch for $z>0$, and to its continuation elsewhere. Commutation and $\det U=1$ give
$$
 d(z)d(-1/z)=1
$$
because the involution interchanges the two complementary projectors at the same $k$. At either fixed point $z=\pm i$ the formula for $d$ is meromorphic. The order of a zero or pole would be doubled in this product, so both singularities are removable with nonzero values.

On the real axis $|d|=1$. The time-ordered series bounds $\|U\|\le\exp(T|k|+\int_0^T(|A|+m)\,dt)$. The projector stays bounded near zero and infinity in the $z$ plane. The same estimate for the reciprocal by the involution therefore gives
$$
 |\log|d(z)||\le C(1+|z|+|z|^{-1}).
$$
A harmonic function on the punctured plane with this growth contains only the constant and logarithm and the first angular harmonics with radial factors $r$ and $r^{-1}$. Indeed the Fourier coefficients on circles solve the radial Laplace equation, and the growth excludes all orders at least two at both ends. Vanishing on both real half-axes eliminates the constant, logarithm and cosine terms. Thus $\log|d|$ is the real part of $i(az+c/z)$ with real $a,c$ (new constants). Dividing $d$ by the corresponding exponential leaves a holomorphic function of constant modulus. Reciprocity gives $a=c$ and hence
$$
 d(z)=\exp\{i[a(z+z^{-1})+b]\},\qquad b\in\pi\mathbb Z .
$$

### The large real momentum coefficient

For $k\to+\infty$ put $P_t=(I+H_p(t)/w_p(t))/2$. Then $\int_0^T\|P'_t\|dt=O(k^{-1})$ by differentiating the unit direction of $(kn+A,m)$. Transport the eigenspaces by $V'=[P'_t,P_t]V$, $V(0)=I$. The generator is off diagonal in the moving splitting and $V^\dagger P_t V=P_0$. Since $P_T=P_0$,
$$
 \int_0^T[P'_t,P_t]\,dt=\int_0^T[P'_t,P_t-P_0]\,dt=O(k^{-2}).
$$
All terms after the first in the ordered series for $V(T)-I$ are also $O(k^{-2})$. In the transported frame the Hamiltonian is $w_p(t)(2P_0-I)-i V^\dagger V'$. Removing the diagonal phase preserves the off-diagonal structure of the second term, whose integrated norm is $O(k^{-1})$. Its first ordered term vanishes upon compression by $P_0$. The remaining terms cost $O(k^{-2})$. Taking the determinant on the two-dimensional positive space gives
$$
 d(z)=e^{-2i\int_0^T w_p(t)\,dt}\big(1+O(k^{-2})\big).
$$

Expand the square root uniformly for this bounded history. With $A_\perp=A-n(n\cdot A)$ and $w=\sqrt{k^2+m^2}$,
$$
 d(z)e^{2iwT}
 = e^{-2i\int_0^T n\cdot A\,dt}
 \left(1-\frac i k\int_0^T |A_\perp|^2dt+O(k^{-2})\right).
$$
The exact determinant form gives a limit at real $z\to+\infty$ only if $a=-mT$. The left side is then constant. The $1/k$ coefficient forces $\int_0^T |A_\perp|^2dt=0$. Taking two nonparallel directions forces $A=0$ throughout, as claimed.

## 4. What kind of lower bound follows?

Fix $m,T,K>0$ and nonzero $q$. Among closed pulses satisfying $|A'|\le L$ almost everywhere and $\int_0^T|A|^2dt\ge\delta>0$, the minimum of $D_K$ is strictly positive whenever the class is nonempty. This family is compact in the uniform norm by boundedness, the common Lipschitz bound and closedness. For real momentum, the unitary evolution gives $\|U_A(T)-U_B(T)\|\le T\|A-B\|_\infty$. Thus $D_K$ is continuous on this compact family, and the only possible zero is excluded. This gives no practical value for the minimum. Without a lower size condition one can scale any pulse down and make the yield arbitrarily small.

For a prescribed closed pulse at constant mass, starting from vacuum, the [exact energy identity](../HDBLAST_INITIAL_STATE_20261213/current.md) identifies $D_K(T)$ with the unmodified electric work. If the electric field also vanishes at both ends, every constant local subtraction proportional to the electric field derivative changes the integrated work by zero. This last statement keeps the imposed history fixed. The [coupled early comparison](calibration.md) ends with a nonzero electric field. Even in the closed test, excitation need not imply thermalization.

[The numerical check](return_test.py) tests the large-momentum expansion and spinor evolution independently of the logical argument.

For that check take $T=2\pi$ and $A=(0.1\sin t,0.2(1-\cos t),0.3\sin 2t)$. The positive compression of the propagator is well defined even when there are transitions. The same large-momentum expansion applies to its determinant. After removing the free and longitudinal phases, minus $k$ times the remaining phase approaches the transverse integral. Along the three coordinate axes these integrals are $2\pi$ times 0.105, 0.050 and 0.065 respectively. At $k=128$ all three estimates are within 0.5% of their limits. A separate test with zero impulse checks free evolution and then a decreasing mass.
