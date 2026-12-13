# How much of the excitation must be present at low momentum?

**A sustained projection of the electric field forces a positive time-averaged excitation even among modes of canonical momentum at most one.** Over the 20 conformal time units in this test, the low-momentum mean exceeds $6.27\times10^{-19}$ in comoving energy units. The proof uses the exact local spinor equation. It allows any incoming phases and does not subtract a vacuum response coefficient.

## Conditions and result

Use the [two orthonormal profiles and spinor conventions](../HDBLAST_AFTER_CONTACT_20261213/history.md) with spatial matrix $\mathcal P$, $\langle\mathcal P^\top\mathcal P\rangle=I$ and $\|\mathcal P\|\le\sqrt{13}$. Take a window $I=[\eta_*-20,\eta_*]$ on which the following bounds hold, for some fixed unit vector $e$ in the two-dimensional space of wave coefficients,
$$
 e\cdot y\ge E_*=3.25\times10^{-8},\qquad |y|\le1.1\times10^{-7},\qquad
 |F|\le.22,\qquad .28<m<.287,\qquad |m'|<1.9\times10^{-11}.
$$
Here $F$ is the local impulse, $F'=\mathcal P y$, and $m$ is spatially uniform. Set $h=(p+F,m)$, $v=h'$, $\omega=|h|$, $H=\Gamma(h)$ and $N=(I_4-H/\omega)/2$. Write $C$ for the rank-two occupied projector, $\Delta=C-N$ and $d\nu=q^2 d^3p/(2\pi)^3$, $q=.303$. Use the [raw excitation](../HDBLAST_INITIAL_STATE_20261213/uv.md) restricted to a canonical radius $L$ no greater than the radius $K$ of the run,
$$
 D_L=\left\langle\int_{|p|\le L}\omega\|\Delta\|_{\rm HS}^2d\nu\right\rangle,
 \qquad \overline D_L=\frac1{20}\int_I D_L\,d\eta .
$$

| Canonical radius $L$ | Lower bound on $\overline D_L/E_*^2$ | Lower bound on $\overline D_L$ |
|---:|---:|---:|
| 1 | 0.000594 | $6.27\times10^{-19}$ |
| $4\times10^6$ | 0.01207 | $1.27\times10^{-17}$ |
| $10^8$ | 0.01448 | $1.52\times10^{-17}$ |

Each row applies whenever $K\ge L$. At some time in the window the instantaneous energy exceeds the corresponding floor. This need not be the last time in the window. The rows overlap and cannot be added. They constrain parts of the **same solution** without rerunning it at smaller cutoff.

For $L=1$, $\omega\le\sqrt{1.22^2+.287^2}<1.254$. The low-momentum mean instantaneous number density, defined by replacing $\omega$ with one in the integral for $D_1$, exceeds $5\times10^{-19}$. This counts particles and antiparticles with both spins since $\|\Delta\|_{\rm HS}^2=2\operatorname{tr}[(I_4-N)C]$. The instantaneous measurement can contain reversible polarization. It supplies no lower bound on the permanently surviving number, heat or energy attributable solely to the electric field.

## Test the exact evolution over the window

Put $\Pi_h=I_4-hh^\top/\omega^2$ in four-vector space. Differentiation at fixed canonical momentum gives
$$
 \Delta'=-i[H,\Delta]+\Gamma(\Pi_h v)/(2\omega).
$$
At a fixed site write $b=(\mathcal P e,0)$, $r=|p+F|$ and $R=L-.22$. Use a radial weight $f$ equal to one for $r\le R-.001$, falling linearly to zero at $R$ and zero afterwards. The support always fits inside the canonical ball. Test with
$$
 X=f(r)\Gamma(b)/(4\omega^2).
$$
For any integrand $Z$, let $\mathcal A Z=\langle\int_{|p|\le L}Z\,d\nu\rangle$. Translate to the kinetic center at each time for angular integration. Using $\operatorname{tr}[\Gamma(b)\Gamma(a)]=4b\cdot a$, the mass derivative drops out by odd symmetry. The projection of the spatial term is exact by orthonormality. Thus
$$
 \mathcal A\operatorname{tr}\!\left[X\,\frac{\Gamma(\Pi_h v)}{2\omega}\right]
 =\tfrac12(e\cdot y)\kappa\int_0^R f(r)\frac{r^2}{\omega^3}
 \left(1-\frac{r^2}{3\omega^2}\right)dr,\qquad \kappa=\frac{q^2}{2\pi^2}.
$$
Write $B(s,m)$ for this radial integral including $\kappa$ with weight one up to $s$. The integrand decreases with $m$, and direct integration gives
$$
 B(s,m)=\frac{2\kappa}3\left[\operatorname{asinh}(s/m)-z+z^3/6\right],
 \qquad z=\frac s{\sqrt{s^2+m^2}} .
$$
Take $B_-=B(R-.001,.287)$ and $B_+=B(R,.28)$. The source pairing is at least $B_- E_*/2$.

Let $a$ be a trapezoid on $I$, rising from zero to one over the first $d$ time units, staying at one and returning linearly to zero over the final $d$. Choose $d=2$ for $L=1$ and $d=1$ otherwise. Integration by parts and the evolution equation yield
$$
 \tfrac12 B_- E_*(20-d)
 \le\int_I\mathcal A\operatorname{tr}
 \left[\left(ia[X,H]-(aX)'\right)\Delta\right]d\eta .
$$
The radial weight and frequency vary in time while the integration measure remains the fixed canonical one. The weights are Lipschitz, so the derivatives in this formula exist almost everywhere and no internal boundary term occurs.

## Estimate the dual norm

The two terms in parentheses are orthogonal in the Hilbert–Schmidt norm since $(aX)'$ is proportional to $\Gamma(b)$ and the trace is cyclic. The commutator satisfies $\|i[X,H]\|_{\rm HS}=f|\Pi_h b|/\omega$, giving $\mathcal A(\|i[X,H]\|_{\rm HS}^2/\omega)\le B_+$ by the same angular integral with $f^2$. Since $|v|<4\times10^{-7}$, differentiation gives
$$
 \|(aX)'\|_{\rm HS}\le\frac{|b|}{2\omega^2}(|a'|+\varepsilon a),\qquad
 \varepsilon=.00041>(1000+2/.28)\,4\times10^{-7}.
$$
The envelope can be integrated over all kinetic momenta using $\langle|b|^2\rangle=1$ and
$$
 \frac\kappa4\int_0^\infty\frac{r^2}{(r^2+m^2)^{5/2}}dr
 =\frac{\kappa}{12m^2}<.005.
$$
With $A_2=20-4d/3$ the three time integrals of $a^2$, $(a')^2$ and $a|a'|$ are respectively $A_2$, $2/d$ and one. Apply Cauchy–Schwarz with weights $\omega$ on $\Delta$ and $1/\omega$ on its test matrix to conclude
$$
 \frac{\overline D_L}{E_*^2}\ge
 \frac{[B_-(20-d)/2]^2}{20[B_+ A_2+.005(2/d+2\varepsilon+\varepsilon^2 A_2)]}.
$$
The [rational checker](low.py) uses integer square-root brackets and positive exponential series to certify the radial and final numerical bounds. The three ratios continue to hold for any positive projection floor replacing $E_*$ under the other stated bounds.
