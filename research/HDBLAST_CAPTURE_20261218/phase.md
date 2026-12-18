# What the two donor populations remember

Coherent preparation · One excitation · $\hbar=1$

Two neighboring contacts on a common cubic lattice retain a phase-dependent signal indefinitely. For an initial state $(|D_1\rangle+e^{i\phi}|D_2\rangle)/\sqrt2$, write $P_i(t)$ for the probability of finding the excitation on donor $i$. In the model below,

$$
\begin{aligned}
 P_1(t)+P_2(t)&=Z_+^2\cos^2(\phi/2)+Z_-^2\sin^2(\phi/2)+o(1),\\
 P_1(t)-P_2(t)&=-Z_+Z_-\sin\phi\sin(\kappa t)+o(1).
\end{aligned}
$$

Here $Z_+^2\simeq0.327903$, $Z_-^2\simeq0.513947$, $Z_+Z_-\simeq0.410518$ and $2\pi/\kappa\simeq133.037$. The total population resolves $\cos\phi$. Recovering the sign of $\sin\phi$ from populations requires a time reference and a known donor ordering. The infinite-time mean of the population difference is zero.

## Spectrum seen from the donors

Take $\mathbb C^2\oplus\ell^2(\mathbb Z^3)$, with equal bare donor energies $\delta=1/8$, pair kinetic operator $K=J(6I-\mathcal A)$ and nearest-neighbor adjacency $\mathcal A$. Set $J=0.08$, $d=6J=0.48$ and $g=\sqrt{d\delta}$. The conversion is $g\sum_{i=1}^2|D_i\rangle\langle r_i|$ plus its adjoint, with $r_1=0$ and $r_2=e_1$. All phases below refer to these real positive couplings. The pair band is $[0,2d]$.

Reflection through the midpoint interchanges the contacts and the donors. For $s=\pm1$ put $D_s=(D_1+sD_2)/\sqrt2$ and $v_s=(|0\rangle+s|e_1\rangle)/\sqrt2$. If $\mu$ is the one-site law of $\epsilon(k)=2J\sum_{\ell=1}^3(1-\cos k_\ell)$ under uniform torus measure, then $v_s$ has law

$$
 d\mu_s(E)=[1+s(1-E/d)]\,d\mu(E).
$$

This follows because the three conditional cosine means at fixed energy coincide and their sum is fixed. In particular the odd weight vanishes linearly at the lower edge. Write

$$
 G(z)=\int\frac{d\mu(E)}{E-z},\quad
 F_s(z)=\delta-z-g^2\int\frac{d\mu_s(E)}{E-z}.
$$

The donor resolvent $\langle D_s,(H-z)^{-1}D_s\rangle$ is $1/F_s(z)$ by eliminating the pair. At this coupling,

$$
 F_-(z)=-z[1+\delta G(z)],\qquad
 F_+(z)=2\delta-z-\delta(2d-z)G(z).
$$

There is a useful elementary check on $G_0=G(0-)$. Strict Jensen gives $dG_0>1$. On the momentum cube $\epsilon(k)\ge4J|k|^2/\pi^2$. Integrating $|k|^{-2}$ over a ball of equal volume can only increase its integral, since all points gained have smaller radius than those lost. Thus $G_0\le(6\pi^2)^{1/3}/(8J)$ and $\delta G_0<1$.

* **Odd state.** The exact root $E_-=0$ is an eigenvalue. Its pair component for donor amplitude one is $-gK^{-1}v_-$, with squared norm $g^2\int E^{-2}d\mu_-(E)=\delta G_0<\infty$. The inverse here acts on this specific vector. The vanishing odd contact factor cancels enough of the edge singularity for square summability. This eigenstate still contains a nonzero pair component.
* **Even state.** $F_+(0-)=2\delta(1-dG_0)<0$. Each $F_s$ decreases strictly off the band, with derivative $-1-g^2\int (E-z)^{-2}d\mu_s(E)$ on the real exterior. Hence there is one even eigenvalue $E_+=-\kappa<0$ and no strictly negative odd eigenvalue.
* **Upper edge.** Symmetry gives $G(2d+)=-G_0$. The two values $F_+(2d+)=2(\delta-d)$ and $F_-(2d+)=-2d(1-\delta G_0)$ are strictly negative. Neither an upper-edge eigenvalue nor a level above the band occurs.
* **Interior.** Both contact densities are strictly positive on $0<E<2d$. The dispersion has isolated nondegenerate critical points. At each interior critical energy there are also regular points on the same energy surface. The density is continuous, with at most square-root cusps, as follows by reducing the dispersion locally to a nondegenerate quadratic form and integrating in polar coordinates in its positive and negative subspaces. On compact interior intervals the positive imaginary part of the contact transform keeps $1/F_s$ locally bounded up to the real axis. Stieltjes inversion therefore gives an absolutely continuous donor measure there. The only remaining candidate singular support is the two endpoints, already checked. Pair modes decoupled from the donors have the free lattice spectrum.

For a normalized bound eigenstate in sector $s$, the donor probability is the spectral weight

$$
 Z_s=\left[1+g^2\int\frac{d\mu_s(E)}{(E-E_s)^2}\right]^{-1}.
$$

In particular $Z_-=1/(1+\delta G_0)$. The normalized eigenvector is $\sqrt{Z_s}(D_s-g(K-E_s)^{-1}v_s)$ in direct-sum notation.

## Time dependence and the threshold transient

Set $A_s(t)=\langle D_s,e^{-iHt}D_s\rangle$ and $\rho=d\mu/dE$. The exact amplitudes are

$$
 A_s(t)=Z_s e^{-iE_s t}
 +\int_0^{2d} e^{-iEt}
 \frac{g^2[1+s(1-E/d)]\rho(E)}{|F_s(E+i0)|^2}\,dE .
$$

Each integral tends to zero by the Riemann–Lebesgue lemma. The odd transient is slow. Its density is $\delta\rho(E)/(E|1+\delta G(E+i0)|^2)$. Near zero the change of variables $u_\ell=2\sqrt J\sin(k_\ell/2)$ gives $\rho(E)=C\sqrt E[1+O(E)]$, $C=1/(4\pi^2J^{3/2})$. The singular term in $G(E+i0)-G_0$ is $i\pi C\sqrt E$, with remainder $O(E)$. This follows by integrating the leading square root explicitly and expanding the analytic Jacobian in powers of $|u|$. Thus

$$
 A_-(t)=Z_-+\sqrt\pi\,\delta C Z_-^2 e^{-i\pi/4}t^{-1/2}+O(t^{-1}),
 \qquad A_+(t)=Z_+e^{i\kappa t}+O(t^{-1}).
$$

For the remainder bounds subtract the lower-edge $E^{-1/2}$ term with a smooth cutoff. The resulting densities have integrable first derivatives on each interval between critical energies. In a three-dimensional saddle chart the nonsmooth integral is an integral over an interval of length proportional to the square root of the distance to the critical energy, with smooth even radial weight. Its Cauchy boundary value has the same square-root regularity, seen by integrating the local half-power terms. One integration by parts suffices. The odd coefficient is about $0.12747$. A finite observation window can retain a substantial transient.

## Populations, phase and averages

Let the initial state be $aD_1+bD_2$, $|a|^2+|b|^2=1$, with no initial pair. Define $\alpha=(a+b)/\sqrt2$ and $\beta=(a-b)/\sqrt2$. The exact site amplitudes are $(\alpha A_+(t)\pm\beta A_-(t))/\sqrt2$, with the plus sign at site one. Therefore

$$
 \begin{aligned}
 S&=|\alpha|^2Z_+^2+|\beta|^2Z_-^2,\\
 P_1+P_2&=S+o(1),\\
 P_1-P_2&=Z_+Z_-\left[(|a|^2-|b|^2)\cos(\kappa t)
        -2\,\mathrm{Im}(\bar a b)\sin(\kappa t)\right]+o(1).
 \end{aligned}
$$

The beat arises from two different stable energies. The Cesàro mean of each site probability is $S/2$. The mean donor block of the density operator is $|\alpha|^2Z_+^2|D_+\rangle\langle D_+|+|\beta|^2Z_-^2|D_-\rangle\langle D_-|$. It has trace $S$ before conditioning on a donor outcome. For $a=1,b=0$ the late site probabilities oscillate in opposition between $(Z_+-Z_-)^2/4\simeq0.005204$ and $(Z_++Z_-)^2/4\simeq0.415721$, with mean $0.210463$ each. Population maxima at the two sites are separated by $\pi/\kappa\simeq66.519$.

For balanced preparation the opening formulas follow directly. The mean of $(P_1-P_2)\sin(\kappa t)$ is $-Z_+Z_-\sin\phi/2$. Thus time averaging after multiplying by a synchronized reference retains the phase quadrature lost by plain averaging. A random uniform phase gives the same mean populations as an equal incoherent mixture. These statements concern ensemble probabilities. A continuous measurement that changes the Hamiltonian dynamics requires a separate model.

**Pair probability and escape.** The total pair-sector probability approaches $1-S$. The weight of the continuous spectral subspace is

$$
 W_{\rm esc}=1-|\alpha|^2Z_+-|\beta|^2Z_- .
$$

The difference $\sum_s |\alpha_s|^2 Z_s(1-Z_s)$, with $(\alpha_+,\alpha_-)=(\alpha,\beta)$, is pair weight retained in the two bound modes. The distinction follows because preparing a bare donor projects onto a bound mode with probability $Z_s$, and detecting the donor within that mode introduces another $Z_s$. For a spatial definition, first let time grow with a fixed finite reflection-symmetric ball about the midpoint, then let its radius grow. The continuous part vanishes on the ball by Fourier decay of finite-site matrix elements. The two bound components have opposite parity and no cross term in that ball. Their exterior tails vanish as the radius grows, including the square-summable threshold mode. The resulting exterior pair probability is $W_{\rm esc}$. For a single initially occupied donor this is about $0.355235$.

## Timing conventions

A common waiting time with conversion switched off multiplies the two degenerate bare donors by the same phase. It cannot set their relative phase. A controlled phase delay in the preparation can be included directly in $b$. A shift of observation time by $\tau$ instead shifts the beat phase by $\kappa\tau$, with no change to $S$.

A different preparation superposes two launches separated by $\tau\ge0$ with conversion active in the intervening time. Specify the state at the second launch as

$$
 \Psi(\tau)=\frac{a e^{-iH\tau}D_1+bD_2}{\mathcal N},\qquad
 \mathcal N^2=|a|^2+|b|^2+
 2\,\mathrm{Re}\!\left[\bar b a\,\frac{A_+(\tau)-A_-(\tau)}2\right].
$$

This is a coherent superposition of histories. It requires a preparation mechanism and a nonzero norm. For $t\ge\tau$ the donor amplitude in sector $s$ is $[a A_s(t)+s b A_s(t-\tau)]/(\sqrt2\mathcal N)$. At fixed delay and late times the surviving part equals

$$
 \frac{Z_s e^{-iE_s t}}{\sqrt2\,\mathcal N}\big(a+s b e^{iE_s\tau}\big).
$$

The even mode sees $e^{-i\kappa\tau}$ and the odd mode sees unity. The normalization depends on the full transient at the delay time. Replacing $\phi$ by a bare energy times a delay misses this dependence.

## Two independent-lattice control

With one separate cubic lattice per contact and a single excitation in total, the Hamiltonian is the direct sum of two identical one-donor problems. Their common denominator is $F_{\rm ind}(z)=\delta-z-g^2G(z)$. It is negative at the lower edge by $dG_0>1$ and negative at the upper edge by $\delta G_0<1$ and $\delta<d$. Thus each copy has one strictly negative bound level, and the two levels are degenerate. For simultaneous preparation,

$$
 (P_1,P_2)\ \longrightarrow\ Z_{\rm ind}^2(|a|^2,|b|^2),\qquad
 W_{\rm esc}=1-Z_{\rm ind}.
$$

The two site populations have no relative-phase dependence even during the transient. A coherent measurement in a rotated donor basis can still detect the original phase. The independent control has no persistent population transfer.

## Numerical checks

The following are rounded evaluations. The sign tests above do not depend on these numbers.

| Sector | Stable energy | $Z$ | Late donor probability from that bare sector | Escaping probability |
|---|---:|---:|---:|---:|
| Even | $-0.04722880560$ | 0.572628073 | 0.327902910 | 0.427371927 |
| Odd | $0$ | 0.716901276 | 0.513947439 | 0.283098724 |
| Independent copy | $-0.02775677729$ | 0.600317193 | 0.360380732 | 0.399682807 |

A reproducible scalar evaluation uses $G(-x)=\int_0^\infty e^{-xt}[e^{-2Jt}I_0(2Jt)]^3dt$, with $I_0$ the modified Bessel function. The change of variables $t=[y/(1-y)]^2$ makes the zero-energy integral finite at both endpoints. The 128- and 256-node results agree to the displayed precision.

~~~python
import numpy as np
from scipy.optimize import brentq
from scipy.special import i0e, roots_legendre

d, delta, g2 = .48, .125, .06
for n in (128, 256):
    u, w = roots_legendre(n)
    y = (u + 1) / 2
    v = y / (1 - y)
    t = v**2
    mass = w * v / (1 - y)**2 * i0e(.16 * t)**3
    def G(x):
        return np.exp(-x*t) @ mass
    def D(x):
        return np.exp(-x*t) @ (t*mass)
    print(n, "G0", G(0), "odd Z", 1/(1+delta*G(0)))
    for even in (1, 0):
        def factor(x):
            return 1 + even*(1+x/d)
        def f(x):
            return delta+x-g2*(factor(x)*G(x)-even/d)
        x = brentq(f, .005, .2, xtol=1e-15)
        Z = 1/(1+g2*(factor(x)*D(x)-even*G(x)/d))
        print("even" if even else "independent", -x, Z, Z**2, 1-Z)
~~~

This experiment has two donor labels, one shared excitation and a fixed time-independent conversion after preparation. The zero-energy odd state depends on the tuned coupling. The model has no two-pair sector, moving source, particle exchange between pairs, collisions or environmental relaxation. Population beats distinguish these two specified Hamiltonians under the stated preparation and readout. They do not identify a unique lattice geometry.
