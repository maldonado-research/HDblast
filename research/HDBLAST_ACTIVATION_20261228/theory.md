# What the incoming vacuum can change at first activation

[Exact arithmetic checks](algebra.py) · [Finite surface Hamiltonian](../HDBLAST_SURFACE_FIELD_20261228/feedback.md) · [Retarded response](../HDBLAST_INDUCED_EXPANSION_20261228/response.md)

## A protected event

Use the common round wall with the finite Hamiltonian linked above. Write
$$
 X=|\Phi|^2/\phi_c^2-1,\qquad F=g^2[X]_+^3,\qquad V=R^2 F,
 \qquad \omega_n^2=n^2+V .
$$
There are $n^2$ real standing waves at each $1\le n\le M$. Use the product incoming conformal vacuum, the subtraction $\omega_n/2$ per oscillator and no other fluctuating inputs. Assume regular unique evolution from $X<0$ through an isolated first upward crossing. The deterministic initial data for the rest of the system are the same in the comparison with the spectator removed.

**First crossing.** The histories with and without this vacuum spectator coincide up to and including the first activation. For a transverse crossing the linearized intrinsic vacuum response of its time and radius has zero variance. These statements hold at any fixed finite cutoff and field weight under the stated assumptions.

While $X\le0$, both $F$ and its first derivatives vanish. The subtracted integrated Hamiltonian is $\sum_{n,i}n c_{ni}^\dagger c_{ni}$, where $c_{ni}$ annihilates the incoming vacuum. Its mean vanishes and it has the vacuum as an exact eigenvector. The averaged pressure is proportional to that same energy. The subtracted square $\Delta$ can fluctuate, but its coefficient in the trace force is zero. The classical balances, initial junction and evolution therefore agree until the first crossing by uniqueness. The corresponding intrinsic source operators annihilate the incoming vacuum throughout this interval. Their causal linear response does too. For an evolution label $u$ and a simple root $X(u_*)=0$,
$$
 \delta u_*=-\delta X(u_*)/X_u(u_*),\qquad
 \delta R_*=\delta R(u_*)+R_u(u_*)\,\delta u_* .
$$
This proves the variance statement, including the shift of the event. In a numerical scheme a step or interpolation spanning the crossing may sample the active side. A residual from such a procedure requires a refinement test.

Changing the receiver threshold or incoming classical wave can move this first crossing. A grazing root lacks the stated derivative. After any active period the state generally carries energy even in a free interval, so the argument does not protect later crossings. Local stress, anisotropic modes, extra fields, incoming geometric noise, different subtractions or a coupling with a tail below threshold can change the conclusion.

## A cubic switch and a sixth-order energy onset

Set $t=\eta-\eta_*$ in conformal time $d\eta=d\tau/R$ and assume a smooth right-hand expansion with $X'_* >0$. Then
$$
 V=a t^3+O(t^4),\qquad a=R_*^2g^2(X'_*)^3 .
$$
On the unperturbed mean history define $Q_n=\langle q_n^2\rangle$, $P_n=\langle\pi_n^2\rangle$, $C_n=\langle q_n\pi_n+\pi_n q_n\rangle/2$. The initial triple at onset is $(1/(2n),n/2,0)$. The equations $Q_n'=2C_n$, $P_n'=-2(n^2+V)C_n$, $C_n'=P_n-(n^2+V)Q_n$ give
$$
 Q_n=\frac1{2n}-\frac{a}{20n}t^5+O(t^6).
$$
In contrast, the instantaneous subtraction $1/(2\omega_n)$ changes at order $t^3$. With $H_M=\sum_{n=1}^M1/n$, summing over complete multiplets and integrating the work equation from $E(0)=0$ at onset gives
$$
 \Delta=\sum_n n^2\left(Q_n-\frac1{2\omega_n}\right)
       =\frac{H_M}{4}V+O(t^5),\qquad
 E'=\tfrac12 V'\Delta,\qquad E=\frac{H_M}{16}V^2+O(t^8).
$$
The leading conformal energy is positive and of order $t^6$. At fixed history the vacuum coefficient of $c_n^2$ in one oscillator's energy obeys $h_n'=V'f_n^2/2$, where $f_n=e^{-in\eta}/\sqrt{2n}$ before activation. Hence $h_n=Ve^{-2in\eta_*}/(4n)+O(t^4)$. The intrinsic energy variance $2\sum_n n^2|h_n|^2=MV^2/8+O(t^7)$ yields
$$
 \frac{\operatorname{sd}(E)}{\langle E\rangle}
 \sim\frac{\sqrt{32M/K}}{H_M V}
$$
for the average of $K$ independent species at fixed total weight and $a>0$. Both absolute scales vanish at onset. The relative measure diverges as $t^{-3}$ and is undefined at zero. This is a fixed-history, fixed-$M$ result for energy, before applying feedback to fluctuations. It gives neither a uniform large-cutoff limit nor the variance of a crossing radius.

## Why classical random initial states are problematic

For one incoming oscillator let $m=\langle c^2\rangle$ and $N=\langle c^\dagger c\rangle$. Positivity implies $|m|^2\le N(1+N)$ by Cauchy–Schwarz. For a centered state its canonical covariance determinant is $(N+1/2)^2-|m|^2\ge1/4$. A finite anomalous moment with $N=0$ violates this requirement, however small the moment. A physical completion must have
$$
 N\ge\frac{\sqrt{1+4|m|^2}-1}{2}.
$$
For a pure squeeze $z=(x+iy)/n$, $m=\bar z/(1-|z|^2)$ and $N=|z|^2/(1-|z|^2)$ saturate the bound. The energy already present at launch is $\sum_n n^3 N_n$ when each copy in level $n$ has the same $N_n$. Its squeeze derivative at zero vanishes, but its second derivative does not. Finite physical random squeezes shift the incoming energy, junction and subsequent history. A mixture of physical states with zero *mean* incoming excitation energy must be supported on the vacuum because each mode number is nonnegative.

For example a formal signed perturbation with $N_n=0$ and nonzero $m_n$ gives
$\Delta_*=\sum_n n\,\mathrm{Re}(m_n e^{-2in\eta_*})$.
On a fixed history its energy starts as $V\Delta_*/2+O(t^4)$. For symmetric draws with no atom at $\Delta_*=0$, half the draws have a negative leading energy. This cannot describe the spectrum of the subtracted Hamiltonian. Derivatives at the vacuum can still be used to reconstruct a quantum observable.

## One Hermitian observable from three derivatives per level

Consider one real output $O$ of the regular retarded **linear** response to a centered intrinsic quantum source. Replace all event evaluations by their first variations, including the shift of each simple root. Along the mean history, a quadratic source pulled back to one incoming real oscillator has the centered form
$$
 A c^2+\bar A(c^\dagger)^2+B c^\dagger c,\qquad B\in\mathbb R.
$$
The same form survives every real linear combination over channels and times, including the susceptibility of the mean history. Equal coefficients across each multiplet follow from the round projection. Write the resulting output perturbation as $\widehat Q_O$ summed over all copies. The output excludes any additional independent measurement or gravitational noise.

Let $g_{x,n},g_{y,n}$ be derivatives of the **full coupled mean output** for equal incoming squeezes $z_n=(x_n+i y_n)/n$ in the level, at zero. Let $g_{N,n}$ be the one-sided derivative at zero for equal incoming number-diagonal occupation $N_n$ per copy, with zero anomalous moment. A mixture of the vacuum and one particle with weights $1-N_n,N_n$ suffices near zero. A quadratic expectation changes by $2\operatorname{Re}(A m)+BN$. The same causal linear operator maps these source derivatives and the intrinsic source to the output. Consequently
$$
 A_n=\frac{g_{x,n}+i g_{y,n}}{2n},\qquad B_n=\frac{g_{N,n}}{n^2}.
$$
For this identification the response to initial number must include the launching constraint and energy ledger. At fixed history, if $E_n^{(0)}$ and $\Delta_n^{(0)}$ denote the subtracted means **per copy** from a vacuum launch, the occupation variation replaces them by
$$
 (1+2N_n)E_n^{(0)}+N_n\omega_n,\qquad
 (1+2N_n)\Delta_n^{(0)}+N_n/\omega_n .
$$
This follows by multiplying each unsubtracted second moment by $1+2N_n$ and subtracting the same identity term. At first activation the squeeze derivatives vanish while $g_{N,n}$ may survive. A number operator alone has a sharp zero on the vacuum.

## Cumulants and an independent check

For one oscillator put $s=|A|^2$ and let $Q$ denote its centered term. Acting on Fock states gives
$$
 Q|0\rangle=\sqrt2\,\bar A|2\rangle,\qquad
 Q^2|0\rangle=2s|0\rangle+2\sqrt2 B\bar A|2\rangle+2\sqrt6\bar A^2|4\rangle .
$$
Taking the norm squared of the first vector, their inner product, and the norm squared of the second vector minus three times the variance squared gives
$$
 \kappa_2=2s,\qquad \kappa_3=4Bs,\qquad
 \kappa_4=16s^2+8B^2s .
$$
The number term kills the vacuum on either outer end of a product. Between two pair terms it acts on excited states and can dominate the higher moments. In a final free interval on a fixed history, for outgoing occupation $N_{\rm out}$ per oscillator, $B=n(1+2N_{\rm out})$ and $s=n^2 N_{\rm out}(1+N_{\rm out})$.

For an independent derivation use $c=\partial_w$, $c^\dagger=w$ on polynomials, with vacuum $1$ and vacuum projection given by the constant term. Near $t=0$, write $e^{t Q}1=M(t)\exp(r(t)w^2/2)$. Equating coefficients gives $M'/M=A r$, $r'=2(A r^2+B r+\bar A)$, $M(0)=1$, $r(0)=0$. Thus the vacuum moment series is
$$
 M(t)=\frac{e^{-Bt/2}}{\sqrt{D(t)}},\qquad
 D(t)=\cosh(\Omega t)-B\frac{\sinh(\Omega t)}{\Omega},
 \qquad \Omega^2=B^2-4s.
$$
Indeed $D''=\Omega^2D$ gives the stated equations for $A r=-(B+D'/D)/2$, with $A=0$ handled by $M=1$. Use the power-series limit for $\Omega=0$. The characteristic function uses $t=i u$ with real $u$ and the square root continued from one. The moment generating function need only exist near zero. A finite Fock vector is analytic near zero since each application raises the maximum occupation by at most two and the norm cost grows at most linearly in that maximum. The characteristic function therefore follows by continuation along the imaginary axis, where $D(iu)$ has no zero.

## Combining levels, species and histories

Sum cumulants with multiplicity $n^2$. For $K$ independent identical species at fixed total weight the same mean susceptibility applies and each contribution to a common output is divided by $K$. The order-$r$ cumulant scales as $K^{1-r}$. For a difference of independent histories add their cumulants with factor $(-1)^r$ on the second. For two events on **one** history combine their coefficient rows first. The separate event operators need not commute. A linear combination defines a single observable and gives no joint probability law for incompatible measurements.

For nonzero variance, write $\gamma_1=\kappa_3/\kappa_2^{3/2}$ and $\gamma_2=\kappa_4/\kappa_2^2$ (excess). With $j$ running over individual weighted copies, $s_j=|A_j|^2$, Cauchy–Schwarz gives
$$
 \gamma_2\ \ge\ \gamma_1^2+\frac{4\sum_j s_j^2}{(\sum_j s_j)^2}.
$$
This uses $(\sum_j B_j s_j)^2\le(\sum_j B_j^2 s_j)(\sum_j s_j)$. A zero-variance vacuum output is sharp and its standardized moments are undefined. A Gaussian surrogate with matched variance discards higher cumulants. The symmetrized two-point kernel alone does not specify them. The formulas above require the particular Hermitian linear map from the full incoming quadratic operators. They do not quantify nonlinear backreaction, a physical measurement protocol, a probability of a change in crossing count or the distribution of a quantized geometry.

Run **python3 algebra.py** for rational checks of the three derivative normalizations, the vacuum moments through order eight by two methods, free energies, independent sums, the positivity bound for pure squeezes and the onset series through the work identity. The checks concern these equations. Numerical evolution and event localization require separate tests.
