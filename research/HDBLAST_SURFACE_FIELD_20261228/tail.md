# Uncomputed modes and a test for a thermal spectrum

[Calculation and tests](tail.py)

## What the cutoff omits

Take a single real conformally coupled scalar on the three-sphere with scale factor $R$. In conformal time $t$ the rescaled harmonics obey
$$
 u_n''+(n^2+V)u_n=0,\qquad n=1,2,\ldots,\qquad V=R^2m_{\rm eff}^2 .
$$
The spatial eigenvalue $n^2-1$ combines with the unit-curvature term from conformal coupling. Each eigenspace contains $n^2$ real oscillators. Use an incoming conformal vacuum with $u_n=e^{-int}/\sqrt{2n}$ up to a constant phase. Take $V=0$ before and after the experiment. The excess energy in outgoing quanta, above the same free vacuum, is
$$
 R^4\rho_{\rm out}=\frac{1}{2\pi^2}\sum_{n\ge1}n^3|\beta_n|^2
$$
in field units with $\hbar=1$. Here $2\pi^2$ is the unit three-sphere volume. This count includes all the oscillators of one field. No extra pair or face multiplier is implicit. A comparison with gravitational units needs the specified action normalization.

Assume a piecewise smooth $C^1$ potential on the finite interval, with $V=V'=0$ at both endpoints. Set $m=N+1$. Select $0<c\le1$ so $\omega=\sqrt{n^2+V}\ge cn$ for all $n>N$. For instance use a lower bound on $V$ to round $\sqrt{1+\min(0,\inf V)/m^2}$ down to a positive number. Throughout this proof the derivatives are in conformal time. Write
$$
 J_1=\int |V'|,\quad J_2=\int |V''|,\quad T_2={\rm TV}_0(V''),\quad
 Q_2=\int |V'|^2,\quad I=\int |V' V''|,\quad Q_3=\int |V'|^3 .
$$
The total variation $T_2$ includes the jumps at knots and the two jumps to zero at the outer endpoints.

Define $\theta'=\omega$, $P=\exp(-2i\theta)$, $f=\omega'/(2\omega)=V'/(4\omega^2)$ and $r=1/(2\omega)$. Write $u=(\alpha e^{-i\theta}+\beta e^{i\theta})/\sqrt{2\omega}$ and $u'=-i\sqrt{\omega/2}(\alpha e^{-i\theta}-\beta e^{i\theta})$. The exact equations are
$$
 \alpha'=f\overline P\beta,\qquad \beta'=fP\alpha,\qquad |\alpha|^2-|\beta|^2=1.
$$
Consequently $|\alpha|\le C=\cosh M$, $|\beta|\le S=\sinh M$ for $M=J_1/(4c^2m^2)$. Indeed the derivative of $\operatorname{arsinh}|\beta|$ is bounded above by $|f|$ wherever it exists, and $\beta$ starts at zero.

Using $P=irP'$ gives
$$
 \beta_{\rm out}=-i\int (rf)' P\alpha\,dt-i\int rf^2\beta\,dt.
$$
Here $rf=V'/(8\omega^3)$ vanishes at both endpoints. Bounding the integrals directly gives $|\beta_{\rm out}|\le B_1/n^3$ with
$$
 B_1=C\left(\frac{J_2}{8c^3}+\frac{3Q_2}{16c^5m^2}\right)
                 +S\frac{Q_2}{32c^5m^2}.
$$

A second integration by parts in the first integral, separately on each interval, gives an upper bound $C\,{\rm TV}_0(G)+S\int (|Gf|+rf^2)$, where
$$
 G=r(rf)'=\frac{V''}{16\omega^4}-\frac{3(V')^2}{32\omega^6},\qquad
 G'=\frac{V'''}{16\omega^4}-\frac{5V'V''}{16\omega^6}
                  +\frac{9(V')^3}{32\omega^8}.
$$
Only the $V''$ term in $G$ can jump. Therefore $|\beta_{\rm out}|\le B_2/n^4$ with
$$
 \begin{aligned}
 B_2={}& C\left(\frac{T_2}{16c^4}+\frac{5I}{16c^6m^2}+\frac{9Q_3}{32c^8m^4}\right)\\
       &+ S\left(\frac{I}{64c^6m^2}+\frac{3Q_3}{128c^8m^4}
                   +\frac{Q_2}{32c^5m}\right).
 \end{aligned}
$$
Comparison with decreasing power integrals yields
$$
 \boxed{\displaystyle\sum_{n>N}n^3|\beta_n|^2\le
 \min\left(\frac{B_1^2}{2N^2},\frac{B_2^2}{4N^4}\right).}
$$
This controls all omitted modes, including any with narrow frequency structure. Convergence relies on the smooth switch. For comparison, a single jump from frequency $n$ to $\sqrt{n^2+\Delta V}$ gives $|\beta|^2\sim(\Delta V)^2/(16n^4)$ by matching $u,u'$. Its energy sum would diverge logarithmically.

## Meaning of the numerical bound

Use a scalar SciPy CubicHermiteSpline V with clamped endpoints. The model for the proof is the unique piecewise cubic with the **shared** sampled values and first derivatives at the given knots and exact zero endpoint values and slopes. Interior data come from the constant and linear coefficients on the interval starting at each knot. Stored times, values and slopes are taken as their exact binary rationals. This avoids interpreting tiny rounding discrepancies of the higher coefficients at knots as physical discontinuities. The code checks the expected continuity and clamping to floating tolerance before reconstructing the polynomial.

On an interval of width $h$ with values $a,b$ and slopes $p,q$, the cubic has Bernstein coefficients $a,a+hp/3,b-hq/3,b$. The coefficients of $V'$ are $p,3(b-a)/h-p-q,q$. The coefficients of $V''$ are twice the successive differences of these three, divided by $h$. Their extrema bound the polynomial ranges. The integral of an absolute value is at most the width times the mean of the absolute coefficients. Use this for $J_1,J_2$ and the product of the bound for $J_1$ on each cell with the corresponding absolute maxima for $Q_2,I,Q_3$. Since $V''$ is linear per interval, summing its absolute changes and jumps gives $T_2$.

The function tail_bound(V,N) computes the boxed bound. For repeated cutoffs first call tail_certificate(V) and use the resulting object's bound(N) method. The calculation uses rational arithmetic with upward rounding of integral bounds to multiples of $2^{-90}$. The frequency ratio is rounded down using an integer square root. To bound the hyperbolic functions, halve $M$ repeatedly until $x\le1/16$. Use $\cosh x\le(1-x^2/2)^{-1}$ from its power series and $\sinh x\le x\cosh x$, then apply the double-angle identities with upward rounding. The float result is rounded toward positive infinity. A very large $M$ may give an infinite bound. The tail bound does **not** include background discretization, interpolation uncertainty relative to the underlying physical pulse, or finite-mode integration error.

Run the following from the study directory with NumPy and SciPy.

    OPENBLAS_NUM_THREADS=1 python3 -IB tail.py

The example uses a cubic rise $3t^2-2t^3$ on $[0,1]$ followed by its time reversal. The program checks the zero input, the variation bound, the sampled remainder through 128 modes at five cutoffs and two spectral examples. This numerical example tests the implementation. The proof covers the infinite tail.

## A thermal falsification test

A zero-chemical-potential Planck spectrum has per-oscillator occupations $b_n=(e^{xn}-1)^{-1}$ for a common inverse conformal temperature $x>0$. Every pair satisfies $b_{2n}=F(b_n)$, $F(z)=z^2/(1+2z)$. For observed or computed occupations $a=N_n$ and $b=N_{2n}$ the least possible maximum absolute discrepancy across the pair is $|a-z_*|$ where
$$
 z_*+F(z_*)=a+b,\qquad
 z_*=\frac{2(a+b)-1+\sqrt{4(a+b)^2+8(a+b)+1}}{6}.
$$
At $z_*$ the residuals have equal magnitudes and opposite signs. Moving in either direction increases one of them since both predicted occupations increase strictly. At $a=b=0$ take the zero-temperature limit. The largest such discrepancy among the available pairs bounds the best global fit from below. Apply thermal_pair to the occupation vector starting at $n=1$, without degeneracy weights. It returns the lower bound and the first index of a pair attaining that bound. If every supplied occupation has an absolute error at most $\varepsilon$, subtract $\varepsilon$ from the bound by the triangle inequality. A positive gap beyond the errors rules out this Planck family. A zero gap would still allow other spectra.

The actual free evolution is unitary. Starting from vacuum it produces a pure squeezed state. For a real standing-wave oscillator its anomalous moment has magnitude $\sqrt{N_n(1+N_n)}$ and the state has even occupation parity. A thermal state at positive temperature has zero anomalous moment and nonzero odd probabilities. Phase averaging alone preserves that parity. Energy in quanta with radiation-like redshift provides no evidence of a thermal plasma without dynamics that redistribute occupations.

## Who supplies the work?

At finite mode cutoff define an instantaneous excess oscillator energy $\mathcal E_n=(|u_n'|^2+\omega_n^2|u_n|^2-\omega_n)/2$ where $\omega_n>0$. The mode equation gives
$$
 \mathcal E_n'=\tfrac12 V'\left(|u_n|^2-\frac1{2\omega_n}\right),\qquad
 \mathcal E_{n,\rm out}=n|\beta_n|^2.
$$

In the local portal let $M(\Phi)=m_{\rm eff}^2=g^2[|\Phi|^2/\phi_*^2-1]_+^3$, with $[x]_+=\max(x,0)$, so $V=R^2 M$. The drive is off at the endpoints because the field is below threshold. This function uses only the wall trace. For $V$ obtained from the exact evolving field,
$$
 V'=2(R'/R)V+R^2\nabla_\Phi M\cdot\Phi',\qquad
 \nabla_\Phi M=\frac{6g^2}{\phi_*^2}[|\Phi|^2/\phi_*^2-1]_+^2\Phi .
$$
The two terms describe scale-factor work and exchange with the trace. If an additional switch $M\mapsto w(t)M$ is imposed by hand, $R^2w'M$ must be accounted for separately.

At finite comoving cutoff define
$$
 X=\frac1{2\pi^2 R^2}\sum n^2\left(|u_n|^2-\frac1{2\omega_n}\right),\qquad
 \rho_\chi=\frac1{2\pi^2 R^4}\sum n^2\mathcal E_n,\qquad
 p_\chi=\frac{\rho_\chi-M X}{3}.
$$
These definitions are a particular subtraction and pressure prescription for checking work. In receiver proper time $d\tau=R\,dt$, with $k=\dot R/R$,
$$
 \dot\rho_\chi+4k\rho_\chi=(kM+\dot M/2)X,\qquad
 \dot\rho_\chi+3k(\rho_\chi+p_\chi)=\dot M X/2 .
$$
The first identity follows by differentiating $R^4\rho_\chi$ with the mode equation. The second moves the expansion contribution to the pressure term. This also shows what the receiver must lose if it alone supplies the mass variation. In a common normalization the symmetric two-face boundary equation
$$
 \partial_n\Phi+Z(\ddot\Phi+3k\dot\Phi-\Delta_{S^3}\Phi/R^2+\mu^2\Phi)
       +\tfrac14(\nabla_\Phi M)X=0
$$
removes $\dot M X/2$ from the two-sided wall budget. Contract with $2\dot\Phi$ to see the factor. If the single added field's action has a relative conversion factor, multiply its force, density and pressure by the same factor. The exchange can reverse sign. In the coupled calculation, the code's $\xi$ includes the $1/(2\pi^2)$ factor and $\delta=2\pi^2 R^2 X$. The same weighting enters gravity and the boundary force.

Propagation on a fixed sampled history omits subsequent changes of the background. A tail bound on this prescribed potential cannot bound the change in the background when the omitted modes themselves are coupled. The finite-mode identity does not establish covariant renormalization, and transient pressure or exchange need not be small merely because the final occupation energy is small. For interpolated $V$ the exact mode identity uses its actual derivative. The separate continuum formula using $\Phi'$ must also control the error in interpolating the trace.
