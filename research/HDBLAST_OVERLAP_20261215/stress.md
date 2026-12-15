# Thermal constraints on an unresolved decay matrix

[Study guide](README.md) · [Thermal correction](cold.md) · [Checks](stress.py)

Work at one momentum in one block with $h=\operatorname{diag}(h_i)>0$, $h_i=\sqrt{p^2+\mu^2r_i^2}$, and Hermitian rate matrix $R$ in the same units as $h$. The occupation satisfies $0\preceq F\preceq I$. Consider

$$
 \dot F=-i[h,F]+A-\tfrac12\{R,F\},\qquad B=R-A.
$$

All power comparisons use the free split energy $\operatorname{tr}(hF)$ at fixed $h$. Redshift work, interaction energy, bath evolution and production require separate accounting. A model using one common kinetic mass has a different energy test.

## 1. Empty bath

For $A=0$ the power removed from the particles is

$$
 \mathcal P=-\operatorname{tr}(h\dot F)=\operatorname{tr}(WF),
 \qquad W=\tfrac12\{h,R\}.
$$

Nonnegative power for every allowed $F$ is equivalent to $W\succeq0$. A projector onto a negative eigenvector witnesses failure. This condition is stronger than $R\succeq0$. Indeed $W\succeq0$ implies $R=2\int_0^\infty e^{-uh}We^{-uh}\,du\succeq0$.

In units of the first energy and width take $h=\operatorname{diag}(1,2)$ and $\Gamma=vv^\dagger$ with $v=(1,\sqrt2)^T$. These are relative widths at rest for rates proportional to mass. For $R=\Gamma$ the occupation along $(3\sqrt2,-2)^T/\sqrt{22}$ gives power $-1/11$. A loss of total count can raise the free energy of the remaining particles.

For any positive vector $x$ define

$$
 K(x)_{ij}=\frac{2\sqrt{x_i x_j}}{x_i+x_j}
 =\operatorname{sech}\left(\tfrac12\log(x_i/x_j)\right).
$$

It is the Gram matrix of $u\mapsto\sqrt{2x_i}e^{-u x_i}$ on $[0,\infty)$, with unit diagonal. Therefore $R=\Gamma\circ K(h)$, using entrywise multiplication and any $\Gamma\succeq0$, preserves each diagonal rate and gives $W=\sqrt h\,\Gamma\sqrt h\succeq0$. This parametrizes **all** matrices passing the empty-bath test. The inverse choice is $\Gamma=h^{-1/2}Wh^{-1/2}$.

## 2. Warm bath and a strict restriction from each pair

At fixed $T>0$ put $f=(I+e^{h/T})^{-1}$ and $g=I-f$. Stationarity uniquely fixes $A=\{R,f\}/2$ and $B=\{R,g\}/2$. Both $A,B$ must be positive semidefinite. Testing the initial derivatives at $F=0$ and $F=I$ proves necessity. Section 3 proves sufficiency. The warm power is $\operatorname{tr}[W(F-f)]$, which can have either sign. Requiring $W\succeq0$ ensures the appropriate sign for semidefinite $F-f$.

For $R_{ii}R_{jj}>0$, set $c_{ij}=|R_{ij}|/\sqrt{R_{ii}R_{jj}}$. Applying the two-dimensional determinant test to $W,A,B$ gives

$$
 c_{ij}\le\min\{K(h)_{ij},K(f)_{ij},K(g)_{ij}\}.
$$

A zero diagonal forces its row and column to vanish. Pairwise tests suffice in dimension two. In higher dimensions they are necessary and larger minors also matter. For $h_j>h_i>0$ one has

$$
 \frac{h_j-h_i}{2T}
 <\log(f_i/f_j)=\frac1T\int_{h_i}^{h_j}(1-f(E))\,dE
 <\frac{h_j-h_i}{T}.
$$

The logarithm of $g_j/g_i$ integrates $f(E)/T$ and is strictly smaller than that of $f_i/f_j$. Consequently

$$
 c_{ij}\le K(f)_{ij}<K(g)_{ij},\qquad
 c_{ij}<\operatorname{sech}\frac{h_j-h_i}{4T}<1 .
$$

At fixed distinct positive energies the bound from $A$ has $K(f)_{ij}\sim2\exp[-(h_j-h_i)/(2T)]$ as $T\downarrow0$. Equality in a non-strict minor bound can occur when that minor is singular. **Any temperature-independent $R$ passing this warm test down to arbitrarily low positive temperature must commute with $h$.** If the diagonal rates stay bounded, the off-energy entries of a temperature-dependent $R$ must vanish in the cold limit. At exactly zero temperature the gain constraint disappears.

In the preceding two-level example let $R=\Gamma\circ K(h)$ and $T=1/\log4$. Now $f=\operatorname{diag}(1/5,1/17)$, $R_{12}=4/3$, and $\det A=-406/65025$. The cold correction passes the energy test and fails the Pauli test for the warm gain.

An explicit family satisfying all three matrix inequalities at **each** $T>0$ is

$$
 \boxed{R=\Gamma\circ K(h)\circ K(f)\circ K(g),\qquad\Gamma\succeq0 .}
$$

For example $\{R,f\}/2=\sqrt f\,(\Gamma\circ K(h)\circ K(g))\sqrt f$. Each of the other two anticommutators cancels its own kernel in the same way. The Schur product theorem proves positivity in any dimension. The product is sufficient and may suppress coherence more than necessary. It changes the off-diagonal rates and requires independent microscopic justification. For stable computation use $\log f_i=-h_i/T-\log(1+e^{-h_i/T})$ and $\log g_i=-\log(1+e^{-h_i/T})$ in the log-ratio formula.

## 3. Exact free-energy inequality

Let $V_s=\exp[-(ih+R/2)s]$, $Y_+(t)=\int_0^t V_s A V_s^\dagger ds$ and $Y_-(t)=\int_0^t V_s B V_s^\dagger ds$. Variation of constants gives

$$
 F_t=V_t F_0 V_t^\dagger+Y_+,\qquad
 I-F_t=V_t(I-F_0)V_t^\dagger+Y_-,\qquad
 Y_++Y_-=I-V_tV_t^\dagger .
$$

These identities preserve the Pauli bounds and prove dissipation without assuming $F$ diagonal or the many-body state Gaussian.

Define $\omega(F)=[F\oplus(I-F)]/b$ in a block of size $b$. Put $C=V_t\oplus V_t$ and $\rho_Y=(Y_+\oplus Y_-)/\operatorname{tr}(Y_++Y_-)$. The occupation evolution on $\omega(F)$ is implemented by a completely positive trace-preserving map,

$$
 \Phi(X)=CXC^\dagger+\operatorname{tr}[(I-C^\dagger C)X]\rho_Y .
$$

The second term measures a positive effect and prepares a fixed state. If its normalizing trace vanishes, $V_t$ is unitary and the second term is zero. Indeed $\operatorname{tr}[(I-C^\dagger C)\omega(F)]=\operatorname{tr}(I-V_tV_t^\dagger)/b$. In particular $\Phi$ fixes $\omega(f)$.

Set $S(F)=-\operatorname{tr}[F\log F+(I-F)\log(I-F)]$, continuously at zero, and $\mathcal F(F)=\operatorname{tr}(hF)-TS(F)$. Since $\log f-\log g=-h/T$,

$$
 \mathcal F(F)-\mathcal F(f)=bT\,D(\omega(F)\Vert\omega(f)).
$$

Here $D$ is quantum relative entropy. Data processing gives $\mathcal F(F_t)\le\mathcal F(F_0)$. A stronger result follows with $\theta=\|V_t\|^2$. For $0<\theta\le1$ the channel is a mixture of weight $\theta$ of the same construction using $C/\sqrt\theta$ and weight $1-\theta$ of the replacement channel $X\mapsto\operatorname{tr}(X)\rho_Y$. Joint convexity followed by data processing gives

$$
 \mathcal F(F_t)-\mathcal F(f)
 \le\theta[\mathcal F(F_0)-\mathcal F(f)]
 \le e^{-t\lambda_{\min}(R)}[\mathcal F(F_0)-\mathcal F(f)] .
$$

The second inequality uses $d\|V_t z\|^2/dt=-(V_t z)^\dagger R(V_t z)$. If the energies are distinct and all diagonal rates positive, the product construction gives $R\succ0$. Indeed the exponentials in $K(h)$ are then linearly independent. Taking the Schur product of $K(h)\succeq\lambda I$ with the remaining factors preserves a positive diagonal lower bound. Strictness can be lost at degeneracy. This covariance free energy equals the physical free energy for gauge-invariant quasifree states. It does not determine higher correlations of general states.

## 4. Two different meanings of balance

The warm construction fixes the Fermi–Dirac covariance, preserves positive gain and loss, and dissipates the covariance free energy. A stronger notion asks for KMS symmetry of the dissipative generator around the many-body Gibbs state, after removing the free phase. Under the stated phase law with only $h$, that symmetry excludes every coupling across distinct positive energies even at fixed $T>0$.

To see this take number-conserving quadratic observables $N_X=a^\dagger X a$ and center them by $\widehat N_X=N_X-\operatorname{tr}(fX)I$. The Gibbs state is $\rho\propto\exp(-N_h/T)$. Its KMS inner product restricted to these observables is

$$
 \operatorname{tr}(\rho^{1/2}\widehat N_X^\dagger\rho^{1/2}\widehat N_Y)
 =\operatorname{tr}(d X^\dagger d Y),\qquad d=\sqrt{f(I-f)}.
$$

Sum in the occupation basis. For $i\ne j$ the weight of the hop $a_i^\dagger a_j$ is the geometric mean of $f_i(1-f_j)$ and $f_j(1-f_i)$. Centering leaves the Bernoulli variance for each diagonal mode. If the covariance law holds for all initial states, the adjoint dissipative law on this subspace is $X\mapsto-\{R,X\}/2$ since the gain cancels the centering term. This operator is self-adjoint in the Hilbert–Schmidt metric. Symmetry in the displayed metric therefore requires commutation with $X\mapsto dXd$. Applying that condition to $X=I$ gives

$$
 Rd^2+d^2R=2dRd,\qquad (d_i-d_j)^2 R_{ij}=0 .
$$

For positive $h_i$, $d_i=1/[2\cosh(h_i/(2T))]$ decreases strictly with energy. Hence $[R,h]=0$. A sufficient kernel for strict balance in the unmodified model is $\mathbf1_{h_i=h_j}$. Inside each equal-energy block diagonalize $R$. Each resulting mode then has gain to loss ratio $e^{-h_i/T}$ when its rate is nonzero, giving a reversible thermal jump pair. The obstruction relies on the absence of a coherent correction beyond the free phase.

## 5. Numerical checks

Run [stress.py](stress.py) with NumPy and SciPy. It checks the two-level failures, all three positivity conditions and the finite-time free-energy contraction for random complex covariances. These are regression checks for the analytic argument.
