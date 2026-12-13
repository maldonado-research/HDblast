# An exact rotating field test of three initial states

This test varies the electric impulse and the mass together. It checks the phases, matrix transport and both derivative corrections in [the current calculation](current.md) along one momentum direction. The background is prescribed and the initial transverse impulse is nonzero in this choice of canonical labels.

## Exact evolution

In four Euclidean components set $u=e_2$, $z=.8 e_1+.6 e_4$ and
$$
 h(t)=r e_3+a(u\cos\theta+z\sin\theta),\qquad
 \theta=.47+\Omega t,\quad a=.7,\quad \Omega=1.3,\quad 0\le t\le .9.
$$
The mass $.6a\sin\theta$ stays positive. Use $v=h'$, $d=h''$, $H=\Gamma(h)$ and $\omega=\sqrt{r^2+a^2}$. With $K=(\Omega/2)\Gamma(z)\Gamma(u)$ and $R(t)=e^{tK}$ the Hamiltonian is $R H_0 R^\dagger$. Thus the exact propagator is $U=R e^{-it H_*}$ with $H_*=H_0-iK$. To compute it, set
$$
 L=-i\Gamma_3\Gamma(z)\Gamma(u),\qquad
 H_*^2=(r^2+a^2+\Omega^2/4)I+r\Omega L,\qquad L^2=I.
$$
On each projector $(I+sL)/2$, $s=\pm1$, the exponential is $\cos(w_s t)I-i\sin(w_s t)H_*/w_s$, with $w_s^2=(r+s\Omega/2)^2+a^2$. The code also evaluates a general matrix exponential for comparison.

Use instantaneous projectors $P,N$ onto positive and negative energies and put
$$
 J_1=P\Gamma(v)N/(4i\omega^2),\qquad J_2=P\Gamma(d)N/(8\omega^3).
$$
Here $\omega'=0$. The [second correction](contact.md) is tested at every sampled momentum without the finite shell restriction to high radii. At time zero fill the graph over $N_0$ of $J=0$, $J_1(0)$ or $J_1(0)+J_2(0)$ in that order. The evolved projector is
$$
 C=Y(I+J^\dagger J)^{-1}Y^\dagger,\qquad Y=U(N_0+J).
$$

## Checks

Write $b=1$ for the instantaneous state and zero otherwise. Put $c=\cos(2\omega t)$ and $s=\sin(2\omega t)$. Since the derivatives are transverse to $e_3$, the three predictions for the vector $\operatorname{tr}[\boldsymbol\Gamma(C-N)]$ in order are
$$
 \frac{v_0s}{r^2}+O(r^{-3}),\qquad
 \frac{d_t-d_0 c}{2r^3}+O(r^{-4}),\qquad
 \frac{d_t}{2r^3}+O(r^{-4}).
$$
For the energy $2\omega\operatorname{tr}(PC)$ all three predictions are
$$
 \frac{|v_t|^2+b(|v_0|^2-2v_t\cdot v_0\,c)}{4r^3}+O(r^{-4}).
$$

There is a further test of the transported initial term. Kato transport is exactly
$$
 W=R\exp[-t(P_0 K P_0+N_0 K N_0)]
$$
because $[P',P]=K-P K P-N K N$. Use the physical off-diagonal approximation
$$
 B=J_1(t)+J_2(t)+e^{-2i\omega t}W[J-J_1(0)-J_2(0)]W^\dagger.
$$
The refined current and energy predictions are $2\operatorname{Re}\operatorname{tr}(\boldsymbol\Gamma B)$ and $2\omega\|B\|_{\rm HS}^2$. The current error is $O(r^{-4})$. The energy error is $O(r^{-5})$ because the off-diagonal block is $O(r^{-2})$ with error $O(r^{-4})$, and $C^2=C$ gives $\operatorname{tr}(PC)=\|PCN\|_{\rm HS}^2+\operatorname{tr}[(PCP)^2]$ with $PCP=O(r^{-4})$.

Run `python -I -B rotation.py` with NumPy and SciPy. The [checker](rotation.py) uses 20 radii between 16 and 448 and five times $0,.37/r,.21,.6,.9$ for every preparation. Each residual is multiplied by the power of $r$ in its error estimate. The largest scaled residuals across all states and samples were about $1.170$ and $.504$ for the leading current and energy, and $.812$ and $.686$ for the refined predictions. The code uses regression thresholds of 1.3 for the leading current and .9 for the other scaled errors. This finite sample checks the formulas independently of momentum integration. It gives no bound on the residual at untested momenta.
