# A weak emitter can send much of its heat along the wall

[Study](README.md) · [Boundary checks and ray integrals](opacity.py) · [Earlier stationary bath](../HDBLAST_RESERVOIR_20270101/bath.md) · [Reference rays](../HDBLAST_RESERVOIR_20270101/return.md)

A scalar wave coupled through a spring provides a specific example. At wall time 228 the receiver emits **0.0379%** of the power of one fully open thermal continuum. Yet **93.5%** of that emission points in directions that meet the wall again by the reference cut. The strongest coupling occurs at small normal momenta, even when the total energy of a quantum is large.

Integrated from opening to the cut, **14.8%** of the emitted comoving energy reaches the wall again on first visits. In this example the receiver absorbs **59.0% of that incident energy**. Later emission has less time to return. These numbers use the direct hot drag and a prescribed wall history. They depend on the microscopic model and the ray approximation.

## What is connected to the bulk?

The [ideal circulator](../HDBLAST_COUPLING_20270101/junction.md) sends the dump input straight to the bulk. Its mechanical spring cannot filter that path. Let $B$ denote the bulk, $E$ an independent hot line and $D$ the dump. For a stationary, linear mechanical load, let $\mathcal A$ be the power transfer between the mechanical line and $E$. With the circulator present, the outgoing occupations for independent inputs obey

$$
 n_B^{\rm out}=n_D,\qquad
 n_D^{\rm out}=(1-\mathcal A)n_B+\mathcal A n_E,\qquad
 n_E^{\rm out}=\mathcal A n_B+(1-\mathcal A)n_E.
$$

These are excess occupations above vacuum per propagating mode, with coherent signals omitted. The two by two scattering matrix of the loaded lines is unitary. Its two cross transmissions therefore agree. A vacuum dump and empty bulk remove thermal bulk emission while the hot line still loses $\mathcal A n_E$ quanta per incident mode to the dump. A separate cold sink would have to accept that power. A dump equilibrated to the same temperature as $E$ restores full emission. The mean force alone gives no dump temperature.

For the calculation below, **connect the mechanical line directly to the bulk** and remove the circulator and dump. Now $\mathcal A$ governs both thermal emission into the bulk and absorption of returning waves. The normal incident force for prescribed wall motion is unchanged. The emitted coherent wave also goes into the bulk, including the wave reflected when the wall is clamped. This reciprocal receiver would change the [earlier pulse history](../HDBLAST_COUPLING_20270101/response.md). We use its late radiation era as a common test trajectory. No switching mechanism is assumed.

## A local boundary with an angular response

Work on a stationary flat patch in bulk length units, with $e^{-i\omega t}$ time dependence. Count one outgoing combination across the two faces. Write $p$ for tangential momentum magnitude, $q=\sqrt{\omega^2-p^2}$ for inward normal momentum and $a=q/\omega$ for the inward cosine. Propagating waves have $0\le p<\omega$. For the mechanical input use a massless scalar $Y$ in $z>0$ with action density $\gamma[(\partial_tY)^2-|\nabla Y|^2]/2$, where $z$ increases into the bulk. At $z=0$ attach its endpoint $\psi_B$ by a spring of stiffness $k_B=\gamma/\tau$ to the wall field $Q$. Variation gives

$$
 F_B=k_B(\psi_B-Q)=\gamma\partial_zY(0)
 =2\sqrt{g_B}\,a_B-g_B\dot\psi_B,\qquad g_B=\gamma a.
$$

Indeed the incident and emerging waves have factors $e^{-iqz}$ and $e^{iqz}$. The incident velocity multiplied by $\sqrt{g_B}$ is the flux amplitude $a_B$. This accounts for the angle dependence of the impedance. Below the propagation threshold a decaying bulk solution can contribute a reactive force and carries zero normal power.

For $E$ use a separate line at each wall point with $g_E=\Gamma$ and the same end equation. Let $k_E=\Gamma/\tau_E$ or set $\psi_E=Q$ for $\tau_E=0$. Take a canonical wall scalar with propagation speed one. Linearizing near the minimum of $.039\tanh^2(Q/.03)$ gives $m^2=2(.039)/.03^2$, so its free frequency squared is $m^2+p^2$. Take $\gamma=10$, $\Gamma=.05$, $\tau=.00343$. Define, for $j=B,E$,

$$
 d_j=1-i\omega g_j/k_j,\quad
 Z_j=g_j/d_j,\quad h_j=\sqrt{g_j}/d_j,\quad
 F_j=2h_j a_j-Z_j\dot Q .
$$

Thus $d_B=1-i\tau q$ and $d_E=1-i\tau_E\omega$. The wall equation $(m^2-q^2)Q=F_B+F_E$ gives
$\chi^{-1}=m^2-q^2-i\omega(Z_B+Z_E)$ and $Q=2\chi\sum_j h_j a_j$.
Choose output signs $b_j=F_j/\sqrt{g_j}-a_j$. Then

$$
 S_{ji}=\delta_{ji}d_j^*/d_j+2i\omega\chi h_jh_i,\qquad
 \boxed{\mathcal A=|S_{BE}|^2=
 \frac{4\gamma q\,\Gamma\omega}{
 |(m^2-q^2)d_Bd_E-i(\gamma q\,d_E+\Gamma\omega\,d_B)|^2}}.
$$

The matrix is symmetric. The identities $|h_j|^2=\operatorname{Re} Z_j$, $(d_j^*/d_j)h_j^*=h_j$ and $\operatorname{Im}\chi=\omega |\chi|^2\sum_j\operatorname{Re} Z_j$ give $S^\dagger S=I$. With $R_j=\operatorname{Re}Z_j$, the upper bound also follows from

$$
 \mathcal A=\frac{4\omega^2R_BR_E}
 {(\operatorname{Re}\chi^{-1})^2+\omega^2(R_B+R_E)^2}\le1.
$$

An incoming bulk ray gives fraction $\mathcal A$ to $E$ and reflects fraction $1-\mathcal A$. The mass term favors $q$ near $m$ when the widths and reactive shifts are small. At thermal energies well above $m$, a small $q$ means near tangency. The response vanishes at exact grazing incidence for fixed $\omega>0$.

For direct hot drag, $\tau_E=0$, a **perfectly transmitting direction** exists. Requiring $\operatorname{Re}\chi^{-1}=0$ and $R_B=R_E$ gives

$$
 m^2-q^2+\frac{\gamma\tau q^2}{1+\tau^2q^2}=0,\qquad
 \omega=\frac{\gamma q}{\Gamma(1+\tau^2q^2)}.
$$

Here $q=9.4732$, $\omega=1892.64$ and $a=.0050053$. This lies at $4.74$ times the opening temperature, well inside the populated spectrum. Setting $\tau_E=\tau$ reduces transmission of this same wave from one to $.08669$. The small angle leaves very little phase space for the high transmission.

## Angular and thermal weights

Keep the [earlier normalization](../HDBLAST_RESERVOIR_20270101/heat.md) with $\mathcal T=TL$, $g_\rho=106.75$, $\ell$ from the $X=2$ fit and $x=\omega/\mathcal T$. For one thermal input per allowed tangential momentum, empty incident bulk and no chemical potential, the emissivity relative to the unfiltered continuum is

$$
 f=\int dW,\qquad
 dW=\frac{x^4\,dx}{24\zeta(5)(e^x-1)}
 3a\sqrt{1-a^2}\,da\,\mathcal A(\omega,\omega a).
$$

The angular measure counts the states in the ball $p<\omega$ per unit area. Its integral without the transmission is one. The emitted normal pressure divided by power is $\int a\,dW/f$. With unit transmission this gives $3\pi/16$. For comparison, delaying the hot line as well as the bulk line follows the equal response times of the [two reservoir example](../HDBLAST_RESERVOIR_20270101/model.md). Only the stationary patch is used here.

| Hot lag $\tau_E$ | Epoch | $\mathcal T$ | $f$ | Pressure / power | Launch share meeting wall by cut |
|---:|---|---:|---:|---:|---:|
| 0 | Opening | 399.399 | .000378996 | .03229 | .93510 |
| 0 | Cut | 111.376 | .00180416 | .08015 | 0 |
| .00343 | Opening | 399.399 | .0000461695 | .04676 | .88383 |
| .00343 | Cut | 111.376 | .000811323 | .09583 | 0 |

## From the first encounter to heat

Use the planar, pure anti-de Sitter [chord calculation](../HDBLAST_RESERVOIR_20270101/return.md) with emission at $e$ and first encounter at $r$ by the original $H=.01$ cut at $t_c\simeq274.105$. At opening the cone spans $0<a<.092395$. If the arrival cosine is $b$, the comoving energy ratio and received frequency are

$$
 D_{er}=\sqrt{\frac{1-a^2}{1-b^2}},\qquad
 \omega_r=\omega D_{er}e^{N_e-N_r}.
$$

Let $r_e$ denote the wall radiation density at emission, $r_a$ its opening value and $N_a$ the opening expansion variable. Integrate $dW$ at the launch temperature against

$$
 dC=\frac{e^{4(N_e-N_a)}}{r_a}\,4\beta\mathcal T_e r_e\,de,\qquad
 \beta=\frac{15\zeta(5)}{\pi^5 g_\rho}.
$$

This weights energy by the radius and includes the emitting area. Write $M=\int dC\,dW$ for total emitted comoving energy in units of opening comoving radiation. On the part of this integral reaching the wall, use weights $1$, $D_{er}$ and $D_{er}\mathcal A(\omega_r,\omega_r b)$ to obtain respectively the launch weight $C_1$, first incident energy $I_1$ and energy $A_1$ transferred to the hot line. Counting that transfer as heat assumes local thermalization. Independent hot emissions are already in $M$.

| Hot lag | $M$ | $C_1/M$ | $I_1/M$ | $A_1/I_1$ | $M-A_1$ |
|---:|---:|---:|---:|---:|---:|
| 0 | .0165047 | .148204 | .148188 | .590435 | .0150606 |
| .00343 | .00551021 | .0677439 | .0677351 | .125055 | .00546354 |

These are coefficients on a fixed history. For example, diluting the hot input occupation to $\epsilon n_T$ scales $M,I_1,A_1$ together by $\epsilon$ while retaining the same absorption law. This is a bookkeeping variation of the incident state. Reducing the coupling would change the absorption law. The last column subtracts only first absorption. Reflected energy $I_1-A_1$ may still return, even at first order in $\epsilon$.

This model assumes a stationary response and incoherent ray transport between encounters. Grazing propagation, a narrow resonance or a long response time can make those assumptions inaccurate. The calculation omits diffraction, coherent interference, higher visits and feedback on the temperature and geometry. It gives no error bound for applying the flat boundary law on the evolving shell.

Run `python3 -IB opacity.py` with the linked studies in sibling directories. The code checks both input columns by solving the endpoint equations, tests reciprocity and unitarity, and recovers the angular moments with unit transmission. It integrates the launch cone both directly and through the arrival time Jacobian. LSODA and Radau trajectories with respectively 64 and 96 time nodes and 96 and 144 spectral and angular nodes agree on the reported observables within relative tolerance $3\times10^{-6}$. Frequencies above $x=50$ contribute less than $6\times10^{-17}$ to $f$ by the Planck tail and $\mathcal A\le1$.
