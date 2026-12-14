# Can an initially excited scalar field carry the missing power?

**A conditional energy test.** The launch might leave the scalar in an excited state. Even with phases selected for efficient transfer, the three spatial degrees tested here would together require more than 3.8 times the shell's entire matter density at the bounce in the four examples with $K=.01$. At 10 nm the smallest such ratio exceeds twelve million. In this restricted continuation the initial fluctuations cannot be treated as a small correction to the expanding background.

We use the $m=.03$, $g=.01$ histories and both matching slices. The inequality applies to classical perturbations or a positive ensemble of classical initial data. It is a test of a proposed transfer law. Before the match we neglect spatial metric perturbations and take the scalar gradient speed to be one. Each angular component couples to a copy of the same passive delayed channel, with no new driving or incoming energy from the transmitted side. At the match only the scalar fluctuation and its normal velocity pass to the linear GR response. The radiation perturbations are set to zero there. Other temperature or metric perturbations, an active bulk, a different dispersion relation, correlated additional sources, or later production can change the answer. The calculation does not constrain every possible quantum state.

## 1. Keep the full returned wave

Write $a=a_0\alpha$, $\dot a=aH$ and $ds=dt/\alpha$ in the [archived shell conventions](../HDBLAST_SHELL_SPECTRUM_20261214/afterturn.md). A prime on a time variable denotes $d/ds$. For scalar degree $j-1$ on a unit three-sphere let $\nu=\sqrt{j^2-1}$, $\kappa=\nu/a_0$ and $p=\kappa/\alpha$. Denote the dimensionless field perturbation by $q$. Let $b$ be the [port function](../HDBLAST_FINITE_CHANNEL_20261213/line.py) and $u$ the homogeneous field velocity. Beyond the barrier join the linear fixed-background test uses

$$
 \ddot q+(3H+D)\dot q+(p^2+W)q+\alpha^{-4}(w-2R A_-)=0,\qquad
 D=g+b^2,\quad W=m^2+u\,\partial_\phi b^2 .
$$

Here $w=q'$, $A_-=A(s-2)$, $A=w-R A_-$ and $R=-.3$. The term in $\partial_\phi b^2$ comes from varying the port loss. Put $v=\alpha q$ and define a positive conformal energy

$$
 E=\tfrac12(|v'|^2+\kappa^2 |v|^2)+\int_{s-2}^{s}|A(\xi)|^2\,d\xi .
$$

At the bounce $H=0$. Then $E_b/\alpha_b^4$ includes the scalar kinetic and gradient terms and the wave energy still in the returning segment. It omits the nonnegative scalar mass term and the energy already transmitted. Thus it gives a lower bound on the positive energy assigned to these perturbations. Square norms may include all degeneracies and an ensemble average with harmonics orthonormal in the spatial mean.

The rescaled equation is
$$
 v''+\alpha Dv'+(\kappa^2+U)v=-\alpha^{-1}(w-2R A_-),\qquad
 U=\alpha^2(W-2H^2-\dot H-DH).
$$

For real modes, use $w=v'/\alpha-Hv$ and differentiate the stored integral. Its derivative is $w(w-2R A_-)-(1-R^2)A_-^2$. The work in $w$ cancels. Completing the square in $A_-$ gives

$$
 E'\le -\alpha D |v'|^2 -(U+H/\alpha)vv'+\frac{H^2 v^2}{1-R^2}
 \le \left(\frac{|U+H/\alpha|}{\kappa}+
 \frac{2H^2}{\kappa^2(1-R^2)}\right)E .
$$

No particular phase, incoming history in the finite segment, or short-wavelength averaging is required for this inequality.

## 2. A conservative exponent

Write $h$ for the matching event and use $H_-$ for the shell rate immediately before it. Suppose the expansion from the bounce lasts at most $T=60$ through the chosen match, $a_b\le4.61$, $\alpha_b\ge.97$, $4.69<a_0<4.71$, $e_b\le.014$, and $\phi\ge.014$ throughout the comparison. These are deliberately loose conditions for the numerical examples, with time in proper model units. They are hypotheses of the bound and have no interval-certification claim.

On expansion without incident flux, $e\le e_b$. The [mass-dependent growth inequality](../HDBLAST_SHELL_SPECTRUM_20261214/cosmology.md) yields $H^2\le e_b(2+e_b)<.17^2$. Then $|u|<.17$, $D\le.01001$ and $|W|\le.00091$. The acceleration equation gives $\dot H\le a^{-2}$, so $|\dot H|\le2a^{-2}-\dot H$. Use
$\int\alpha\dot H\,dt=\alpha_h H_- -\int\alpha H^2\,dt$ and
$\int\alpha H^2\,dt\le.17(\alpha_h-\alpha_b)$.
Integrating the preceding differential inequality gives $E_h\le e^J E_b$, where one can use

$$
 J=\frac{\alpha_h(3\cdot.17-H_-+.01001+.00091T)
      +2T/(4.69^2\cdot.97)+1/(2\cdot.97^2)}{\nu/4.71}
 +\frac{2\cdot.17}{(1-R^2)\cdot.97\,(\nu/4.71)^2}.
$$

The last two contributions to the estimate use
$\int H\alpha^{-2}dt\le 1/(2\alpha_b^2)$ and
$\int H^2\alpha^{-1}dt\le.17/\alpha_b$.

## 3. Carry both field quadratures into the GR calculation

Use the [adjoint readout](power.py) from the matching time to the final radiation cut. Start this test with $F=q$, $P=\dot q$ and zero fluid perturbations. This identifies normal velocities across the change of models. Let $f,l$ be the final curvature response to unit $F,P$ at the match. For $p_h=\nu/a_h$ define

$$
 C^2=(f-H_- l)^2/p_h^2+l^2 .
$$

By Cauchy–Schwarz the final mean-square curvature carried by this scalar degree is at most $2 C^2 E_h/\alpha_h^4$, since the field contribution at the match is $\alpha_h^4[(\dot q+H_-q)^2+p_h^2q^2]/2$. The estimate permits arbitrary phase coherence between the scalar quadratures.

Let $H_+$ be the GR Hubble rate just after the match. The finite-time vacuum coefficient returned by the code satisfies $24\pi^2\ell^2 A_{\rm vac}=p_h^2[(f-H_+l)^2+p_h^2l^2]$ with $\ell=\bar M_4L$ in natural units. Use it as a way to recover a norm of the linear transfer. The triangle inequality accounts for the jump in $H$,

$$
 |u_h|(p_h/H_+)^2 C
 \le G=\frac{|u_h|\ell}{H_+^2}\sqrt{24\pi^2 A_{\rm vac}}
        \left(1+\frac{|H_+-H_-|}{p_h}\right).
$$

This use of the transfer does not assume vacuum initial data. Producing a specified mean-square curvature $P_j$ at the cut therefore requires

$$
 \frac{\rho_{{\rm seed},j}}{\rho_b}\ge
 \frac{u_h^2 P_j}{2 e_b G^2}
 \left(\frac{\nu}{a_b H_+}\right)^4 e^{-J} .
$$

Here $\rho_b$ is the background shell matter density, excluding the tension. High initial physical frequencies make this test stringent.

## 4. Three degrees suffice for this specific target

Take $P_j\ge2\times10^{-9}/j$ as a test of a smooth, nearly scale-invariant curvature spectrum. The factor $1/j$ corresponds to the approximate logarithmic width per degree at large $j$. This is a spectral assumption, not a measurement of individual harmonics. For $k_*=.05$ per Mpc and present radius $R_0$ choose $j=\lfloor x k_* R_0\rfloor$ for $x=1.6,1.8,2$. They correspond to approximately .08, .09 and .10 per Mpc. Compare $K=.01$ with the illustrative 10 nm length. In each row the three energies add by orthogonality. All other degrees are omitted.

| Input | Match $\ln\alpha_h$ | Lower estimate of the seed fraction at $K=.01$ | Lower estimate at 10 nm |
|---|---:|---:|---:|
| 0 | 6 | 5.90 | $1.315\times10^7$ |
| 0 | 7 | 3.87 | $1.244\times10^7$ |
| 1 | 6 | 5.89 | $1.379\times10^7$ |
| 1 | 7 | 3.86 | $1.304\times10^7$ |

[Code](seedcost.py) and [numerical values](seedcost.csv). The adjoint is integrated twice at different tolerances. The reported estimates depend on numerical transfer coefficients and the stated background bounds. They are not validated interval enclosures. This outcome challenges a passive route from the initial classical scalar alone. It leaves open other ways of producing perturbations, including fluctuations generated later during the dissipative phase.


**Where the matching approximation matters.** At $K=.01$ and $\ln\alpha_h=7$ the tested modes have physical wavenumber times $L$ of about .665–.831 at the match. This is the most conservative example with respect to the inverse bulk length. At the earlier match the range is 1.81–2.26. The 10 nm comparison reaches about 66–227 across the two matches. These last two calculations extrapolate the four-dimensional perturbation equations above $1/L$. The larger ratios should be regarded as stress tests of the assumed transfer. All cases require the earlier fixed-background scalar propagation to be valid back to the minimum.
