# Does the prescribed thermal system have a solution from an empty start?

[Study guide](README.md) · [Equations](first.md) · [Energy bound](cooling.md)

**The prescribed thermal problem has a unique solution on every finite expansion interval.** First solve with a finite upper momentum cutoff. Section 4 removes that cutoff by controlling the high-momentum tail. The apparent difficulty at zero radiation energy is a fourth root in the bath temperature. In the actual evolution coefficients it appears inside functions that become flat at zero. The nonzero gap condition needed for that statement is uniform for each fixed finite grid of masses and finite cutoff. Exact degeneracies can also be included.

This is a result about the [particular local thermal model](first.md), with its normal occupation jump, fixed positive masses, fixed positive width parameter, and the prescribed shared or independent widths. It says nothing about existence for a general rate model, a renormalized field theory or a bath whose individual scattering states must themselves be evolved.

## 1. Evolve three scalar histories

Let $n=\log a$ and $E=Y+W$ be the total comoving energy including the fixed hidden component. Start at $(J,V,E)=(J_i,0,400)$ with the heavy covariances zero before production. Fix $1<y_{\max}<\infty$ and take $0\le n\le n_f<\infty$. There is one prescribed crossing of each $1\le y\le y_{\max}$ at $n=\log y$, provided the interval reaches it. Use right limits for the occupations at crossing and left limits in the source. The single shell crossing at the initial endpoint has zero measure.

Given trial continuous functions $J,V,E$ with $E$ bounded away from zero, use
$$
 q=\sqrt E/a^2,\qquad T=t_c(V_+)^{1/4}/a,\qquad
 s=1-\exp[-\beta J_+/(\kappa^2 a^3q)].
$$
Positive parts extend the equations to trial values outside the desired domain. Solve the finite-dimensional linear equation for each shell,
$$
 F'=\frac{-i[h,F]+A-LF-FL^\dagger}{gq},\qquad
 F^+=(1-2s)F^-+sI .
$$
Use the continuous cold prescription for the matrices at $T=0$. By the two positive sources $A$ and $L+L^\dagger-A$, variation of constants preserves $0\preceq F\preceq I$. The jump also preserves this interval because it is the convex mixture $(1-s)F^-+s(I-F^-)$.

Define the updated histories by integrating the following right sides from the initial point. Evaluate them on the trial histories and their shell solutions.
$$
 \begin{aligned}
 J'&=-\mathbf1_{a\le y_{\max}}\frac{\kappa^3 a^3}{N\beta}
       \sum_j 2h_j(n,a)(F^+_{jj}-F^-_{jj})(n,a),\\
 V'&=\frac a{gq}\int \operatorname{tr}[(hL+L^\dagger h)F-hA]\,dC,\\
 E'&=aJ+\int \sum_j\frac{a\mu^2r_j^2}{h_j}F_{jj}\,dC .
 \end{aligned}
$$
Set the first right side to zero beyond the cutoff. Every momentum integral runs from zero to $y_{\max}$ with $dC=2\kappa^3 y^2dy/(N\beta)$. The measure is finite. The scalar solutions are continuous and absolutely continuous on bounded intervals, with the differential identities understood almost everywhere. The source may switch off discontinuously when the last shell crosses.

## 2. Why the map contracts on short intervals

The coefficients are uniformly bounded and Lipschitz in the trial values on each compact set with $E>0$. For the only delicate point, set $x_i=\exp[-h_i/(2T)]$. Then $\sqrt{f_i}=x_i/\sqrt{1+x_i^2}$ and $\sqrt{1-f_i}=1/\sqrt{1+x_i^2}$. The positive lower bound on $h_i$ makes $x_i$ and its derivative in $V$ tend uniformly to zero as $V\downarrow0$. A factor $\exp[-c/V^{1/4}]$ beats every inverse power of $V$ when $c>0$.

The drift also uses $D_i/(D_i+D_j)$ with $D_i=x_i/(1+x_i^2)$. For equal masses this is identically one half. Otherwise, after ordering $h_i>h_j$, use
$$
 \frac{D_i}{D_j}=
 \exp[-(h_i-h_j)/(2T)]\,\frac{1+x_j^2}{1+x_i^2},\qquad
 h_i-h_j=\frac{\mu^2(r_i^2-r_j^2)}{h_i+h_j}.
$$
The gap has a strictly positive lower bound for each such pair, uniform over the compact momentum and time range. Hence the ratio and its $V$ derivative again tend to zero. Reversing the indices changes the normalized fraction to its complement. This proves the Lipschitz statement across the clipped boundary. The constants need not stay bounded if different masses approach degeneracy or the cutoff is removed.

For a short interval of length $\ell\le1$ following an already fixed history, compare two trial triples with the same starting values. On either side of a crossing the integral equation and Grönwall's inequality bound the change in the shell solution by a constant times its initial difference plus a constant times $\ell$ times the sup norm of the change in the trial triple. At the crossing the old difference is multiplied by a scalar of magnitude at most one. The new contribution is at most $|\delta s|$ because $\|I-2F^-\|\le1$. There is at most one such event in each shell and its time is independent of the trial functions. This gives a uniform Lipschitz bound on the shell response, including both traces used at the moving boundary.

The shell solutions are measurable in $y$ by continuous dependence on parameters on either side of the prescribed event. The pre-jump value at $y=a$ is obtained by the unjumped equation, so it does not require a pointwise trace of an arbitrary equivalence class of functions. The three scalar right sides consequently have a common Lipschitz bound in the sup norm of the trial histories. They depend only on values up to the integration time. Integrating them gives a Lipschitz constant at most $C\ell$ for the update. Boundedness ensures that a closed sup-norm ball about the starting triple maps into itself for small enough $\ell$, keeping $E>0$. Taking $C\ell<1$ gives a unique local fixed point by contraction.

## 3. Positivity, conservation and continuation

Where $J\le0$ its source vanishes. Where $V\le0$ the gain is zero and the [cold power matrix](cold.md) is positive semidefinite, so $V'\ge0$. Neither component can enter a negative interval from nonnegative data. The positive parts can therefore be removed.

Put $D=\int a\operatorname{tr}(hF)\,dC$. Differentiate separately in swept and unswept regions. The moving-boundary contribution at $y=a$ is
$$
 \frac{2\kappa^3a^4}{N\beta}\operatorname{tr}[h(F^+-F^-)]=-aJ'.
$$
It vanishes after the last crossing. The collision terms give $-V'$, the commutator with $h$ contributes zero, and $(ah_j)'=a\mu^2r_j^2/h_j$. Thus $E=aJ+D+V+W$ by equality of derivatives and initial values. In particular $0\le E'\le E$, so $400\le E\le400a$. Each nonnegative component is bounded on every finite interval and $q$ stays positive. The short interval construction can now be repeated to any finite $n_f$, with bounds depending on that horizon and cutoff. This also proves the stress inequalities used in the thermal comparison.

The result covers a regulated expanding system with finitely many flavours and a continuum of comoving momenta on a bounded interval. Uniform energy comparisons at finite cutoffs do not by themselves prove convergence as the cutoff is sent to infinity.

## 4. Removing the upper momentum cutoff within this rate equation

The pointwise Lipschitz estimate on a bounded interval loses uniformity at high momentum. We can replace it by an integrable estimate. This step is specific to the positive masses, exponentially small thermal gain, empty initial gas and single production surface. It is not a statement about the ultraviolet behavior of an interacting quantum field theory.

Fix any finite horizon $H$ in $n$ and a bounded set of trial histories with $E$ bounded away from zero. Constants below may depend on these bounds, the horizon and the fixed finite mass grid. For $y>e^H$ no production occurs by $H$. On that tail there are positive constants such that
$$
 c(1+y)\le h_i\le C(1+y),\qquad
 |h_i-h_j|\ge c/(1+y)\quad\text{for unequal masses}.
$$
The second estimate follows by differencing squared energies. In this section constants $c,C>0$ may change between estimates.

For $b>0$, extend $\psi_b(V)=\exp(-bV^{-1/4})$ by zero at $V\le0$. For $V>0$ put $x=bV^{-1/4}$. Then $\psi_b'=x^5e^{-x}/(4b^4)$. For the factors $x_i$ of §2, $b=a h_i/(2t_c)\ge c(1+y)$. Both the exponential and its derivative in $V$ are bounded by $Ce^{-cy}$ on the bounded trial set. The rate seed is bounded, so
$$
 \|A\|+\operatorname{Lip}_V A\le Ce^{-cy}.
$$
For a ratio across unequal energies we instead have $b=a|h_i-h_j|/(2t_c)\ge c/(1+y)$. The bounded function $x^5e^{-x}$ gives $\operatorname{Lip}_V L\le C(1+y)^4$. All other factors in the ratio formula and the derivative of $z/(1+z)$ for $z\ge0$ are bounded as needed. Equal energies give the constant fraction one half. In particular $L$ itself stays bounded. The large bare $h$ need not be bounded independently of $y$.

The homogeneous propagator generated by $-(ih+L)/(gq)$ is contractive, since its Hermitian part is negative semidefinite. Starting with zero occupation gives $\|F(n,y)\|\le Ce^{-cy}$. For two trials, subtract the equations and propagate the difference with the first trial's homogeneous propagator. The forcing consists of the difference of $A/(gq)$ and terms in which a difference of $(ih+L)/(gq)$ multiplies the second occupation on one side. Writing $\epsilon(n)$ for the largest scalar trial difference through $n$ gives
$$
 \|\delta F(n,y)\|\le C(1+y)^4e^{-cy}\epsilon(n) .
$$
This estimate uses the same empty history at $n=0$. It applies equally to continuing a fixed past. The scalar energy integrands, their Lipschitz bounds and the derivatives needed for conservation are therefore dominated by integrable polynomials times exponentials, including the $y^2$ density of states. On $0\le y\le e^H$ use §§1–3. The same contraction now works for the full integral. The energy bounds control continuing the solution on the entire horizon, and the argument applies for arbitrary finite $H$.

Finally let $M>e^H$ be a finite cutoff and compare the two fixed points. Both lie in the same bounded scalar range by positivity and conservation. The omitted contribution to the scalar update is at most $Ce^{-cM}$, absorbing powers of $M$ in a smaller exponent. On the common interval the shell variation estimates above and in §2 hold with constants independent of $M$. Hence the sup difference of the three histories obeys
$$
 \epsilon(n)\le Ce^{-cM}+C\int_0^n\epsilon(u)\,du .
$$
Grönwall gives exponential convergence on the chosen finite horizon, with no assertion of a useful numerical prefactor or uniformity as $H\to\infty$. This establishes existence, uniqueness and cutoff convergence for the continuum **rate model** with the stated shell convention. The energy inequalities used for [the thermal exclusions](cooling.md) apply directly to its convergent integrals, including the strict margins. No physical thermalization mechanism or field-theoretic renormalization follows from the cutoff argument.
