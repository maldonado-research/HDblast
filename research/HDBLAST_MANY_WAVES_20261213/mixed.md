# Ten waves at five wavelengths in the same evolution

**Five pairs of spatial waves can evolve together and still carry only a tiny share of the shell energy.** For the profiles below the absolute modified density of the waves and the charged field together stays below $1.242\times10^{-13}$ in shell units through proper time .002. This is below $1.79\times10^{-11}$ of the scalar kinetic density on $300000\le s\le.002\lambda$.

Use the [growth experiment](growth.md) with its mass-only first-slope preparation, fixed logarithmic subtractions, $q=.303$, squared seed norm $10^{-35}$, zero initial electric coefficients, both incoming signals at both resolutions and either contact gap convention. Retain two waves at each listed positive curl in the **same** calculation. The initial magnetic coefficients may have any signs and split. Keep the cutoff constant in $[K_0,2.5\times10^{10}]$. All spinors evolve locally throughout, without transport, magnetic deflection or collisions. The result covers these specific profiles and subspaces, leaving the general 635-mode question open at late times.

| Curl indices | Waves | $K_0$ | Trial $R$ | $Q_+$ below | Excitation required at a hit exceeds |
|---|---:|---:|---:|---:|---:|
| 4, 6 | 4 | $10^9$ | $4\times10^8$ | $7.3\times10^8$ | $10^9$ |
| 4, 6, 8 | 6 | $3.5\times10^9$ | $1.2\times10^9$ | $10^{10}$ | $1.2\times10^{10}$ |
| 4, 6, 8, 10 | 8 | $10^{10}$ | $3\times10^9$ | $8.7\times10^{10}$ | $9.5\times10^{10}$ |
| 4, 6, 8, 10, 12 | 10 | $2.49\times10^{10}$ | $7\times10^9$ | $6.2\times10^{11}$ | $6.4\times10^{11}$ |

The argument combines the [spectrum bounds](spectrum.md) with the [Clifford torus estimate](torus.md). We start a scattering comparison partway through the evolution, paying explicitly for the quantum state already present. An angular weight singles out the last wave pair without increasing the transverse cost. The table compares a budget with the cost of a hypothetical excursion. None of the trial values is a fitted pulse amplitude.

## 1. Smooth fields that align on a torus

Use the oriented coframe $(\eta_H,\operatorname{Re}\theta,\operatorname{Im}\theta)$ of the [torus calculation](torus.md), writing $\eta_H$ for the Hopf form to distinguish it from time. Let
$$
 \xi=2z_1z_2,\qquad X=|z_1|^2-|z_2|^2,\qquad
 r=\sqrt{1-X^2},\qquad \xi=r e^{i\chi}.
$$
The angular variable $\chi$ is uniform on a circle independently of $h=X/2$, which is uniform on $[-1/2,1/2]$. For $j=1,\ldots,M$ with $M$ the number of pairs, take
$$
 \Omega_j=\xi^j\eta_H+i j X \xi^{j-1}\theta,\qquad
 s_j=\frac{(2j+1){2j\choose j}}{(j+1)4^j}.
$$
The two real profiles are $\sqrt{2s_j}$ times the real and imaginary parts. They are smooth even at $\xi=0$. The identities
$$
 d\xi=2i\xi\eta_H+2X\theta,\quad
 dX=-\bar\xi\theta-\xi\bar\theta,\quad
 d\eta_H=i\theta\wedge\bar\theta,\quad d\theta=2i\eta_H\wedge\theta
$$
give
$$
 d\Omega_j=(j+1)i\xi^j\theta\wedge\bar\theta
       -2j(j+1)X\xi^{j-1}\eta_H\wedge\theta
       =(2j+2)*\Omega_j .
$$
Thus the curl index is $n_j=2j+2$.

The longitudinal profiles along $\eta_H$ are $\sqrt{2s_j}r^j(\cos j\chi,\sin j\chi)$. Transversely each pair consists of orthogonal vectors of length $\sqrt{2s_j}j|X|r^{j-1}$ whose orientation varies at frequency $j-1$. Orthogonality across pairs follows by angular integration. With $I_j=\int_0^1(1-X^2)^j dX$, integration by parts gives $\int_0^1 X^2(1-X^2)^{j-1}dX=I_j/(2j)$. Each squared norm is consequently $s_j(j+1) I_j=1$.

## 2. A radius and a delayed test

Put $a_j=1.3$ for $j<M$, $a_M=1$. Group the impulses $A'=y$, $A(0)=0$ in real pairs $A_j$ and set $b_j=\sqrt{s_j/a_j}A_j$. Stop at the first $|b|=R$ or the deadline. The weights obey
$$
 1\le a_j/s_j<4,\qquad n_j a_j/s_j\le n_M/s_M,\qquad j^2 a_j\le M^2 .
$$
As in [the single-wavelength calculation](torus.md), $x=x_0+cA$ gives
$$
 P_{\max}=\max\sum_i\frac{x_i^2}{2c_i}
 \le4\times10^{-27}+2(3.17\times10^{-18})R+
 \frac{5.65\times10^{-9}n_M R^2}{24s_M}.
$$
By the [integrated mass-work comparison](../HDBLAST_FIRST_PULSE_20261213/masswork.md) we have $\max Q_+<2\max(P_{\max},10^{-12})$. The right side is below the budget in the table using the displayed ceiling for $P_{\max}$. This argument uses the [sharp shell estimates](model.md) up to a possible first $Q_+=4.5\times10^{12}$, which the smaller budget excludes before or at the trial hit.

The [full-band energy bounds](spectrum.md) give prefix maxima of $Q_+$ below $.4,26,1710,14000$ at conformal times $400000,420000,440000,450000$. Integrating $|y|\le\sqrt{Q_+/.48}$ on these four consecutive intervals gives $|b|\le|A|<3500000$ through $t_0=450000$. Thus a hit at time $T$ requires $T>t_0$. Let
$$
 T_*=456000,\qquad \varepsilon=3500000/R,\qquad
 d(t)=b(t)-b(t_0),\qquad t_0\le t\le T.
$$
Then $T-t_0<T_*$ and $|d(t)|\le(1+\varepsilon)R$, $|d(T)|\ge(1-\varepsilon)R$.

For the new scattering interval, label momentum by $p'=p+\mathcal P A(t_0)$ and let $F=\mathcal P[A(t)-A(t_0)]$. The retained canonical ball in $p$ is unchanged. Only the test cylinder uses $p'$. We compare to a hypothetical instantaneous vacuum at $t_0$ on the **actual** trajectory, bounding the error in Section 5.

## 3. Angular weight and transverse cost

Let $u_j=(\cos j\chi,\sin j\chi)$. The signed terminal longitudinal displacement at $h=0$ is
$$
 L_0=\sum_{j=1}^M\sqrt{2a_j}\,u_j\cdot d_j(T).
$$
Choose $\gamma$ with $u_M\cdot d_M(T)=|d_M(T)|\cos(M\chi-\gamma)$, allowing any $\gamma$ when this pair vanishes. Set
$$
 W=1+.6\cos(2M\chi-2\gamma).
$$
This weight has mean one. In $L_0^2$ the only term at frequency $2M$ comes from the last pair. With $\mathbb E$ denoting uniform angular average,
$$
 \mathbb E[W L_0^2]=1.3 |d(T)|^2 .
$$
The transverse contribution has different frequencies. Identify its plane with complex numbers in the fixed $\theta$ frame. Up to a fixed rotation or conjugation, its two real components are encoded by
$$
 F_\perp=2\sqrt2\,h\sum_{j=1}^M
      \sqrt{a_j}\,j\, r^{j-1} e^{i(j-1)\chi}(d_{j,c}-i d_{j,s}).
$$
Indeed in axes $(\operatorname{Re}\theta,\operatorname{Im}\theta)$ the combination $d_{j,c}\operatorname{Re}(i\xi^{j-1}\theta)+d_{j,s}\operatorname{Im}(i\xi^{j-1}\theta)$ has the norm of the corresponding complex coefficient. Define $V(t,\chi)$ by the sum with $r=1$, divided by $M$ and omitting the prefactor $2\sqrt2 h$. Then
$$
 J^2=\frac{1}{R^2 T_*}\int_{t_0}^{T}|V|^2\,dt,\quad
 \mathbb E J^2\le (1+\varepsilon)^2,\qquad B^2=1.001 J^2+.01 .
$$
Crucially, $J^2$ contains only frequencies of magnitude at most $M-1$. Therefore
$$
 \mathbb E[B^2 W^{7/3}]=\mathbb E B^2\,\mathbb E W^{7/3},\qquad
 \mathbb E B^2\le b_2=1.001(1+\varepsilon)^2+.01.
$$
The first identity follows by shifting $\chi$ in steps of $\pi/M$ and averaging. Also $\mathbb E W^{7/3}\le1.28$ by the cubic Taylor upper bound about one, since the fourth derivative is negative and the first and third centered moments vanish.

## 4. A common band for the comparison

Let $C=2\sqrt2 M$, $D_d=\sqrt{2\sum a_j}$ and $L_{\max}=D_d(1+\varepsilon)R$. For choosing $U$ round $D_d$ upwards to the next multiple of $10^{-14}$ before forming $L_{\max}$. Use
$$
 U=\left\lfloor 3\sqrt{L_{\max}/(3.141 T_*)}\right\rfloor+1,\qquad
 H=10U/(C R).
$$
Retain $|h|\le H$. In all bounds on the band width the checker rounds $\sqrt2$ down for an upper bound on $H$. Let $L$ be the absolute terminal longitudinal displacement at the position and
$$
 \ell=(|L_0|-.0011R)_+.
$$
Since $|1-r^j|\le4M H^2$, the signed longitudinal displacement differs from $L_0$ by at most $4M H^2 L_{\max}<.0001R$. Thus $L\le L_{\max}$ and wherever $\ell>0$, $L\ge\ell+.001R$. We use only these latter angles. Similarly
$$
 |F_\perp|\le B_*=C R H\sqrt M(1+\varepsilon),\quad
 \int_{t_0}^T |F_\perp|^2dt \le C^2 R^2 h^2 T_* B^2 .
$$
For the second estimate, replacing $r^{j-1}$ by one in the sum divided by $M$ costs at most $4M H^2\sqrt M(1+\varepsilon)R$. Apply $(u+v)^2\le1.001u^2+1001v^2$ and the [band checks](mixed.py). These give $B_*<.01(.001R)$ and
$$
 L_{\max}+B_*+U+15(3500000)<K_0.
$$
The last term allows the translation of the cylinder by the early impulse using the [band evaluation bound](profiles.md). The test therefore counts only momenta that have been present in the evolution since contact.

## 5. Excitation that would be required at a first hit

Use $\delta=.002$, $\rho=1-2\delta$, $\mu=.28612$ as an upper mass bound and $\mathfrak a=\pi T_*\mu^2/\rho$. Apply the [scattering and Gaussian integration argument](torus.md) on the shorter interval in $p'$, with longitudinal trim $\delta$ and $C$ in place of its transverse coefficient $M$. Its Gaussian-width test holds since $B\ge.1$ and $HCR=10U$. The integrated gain and endpoint error satisfy
$$
 G\ge\frac{.999^2 q^2\rho^{5/2}}{2\pi^3\mathrm e T_*^{3/2} C R}
      \mathbb E Z,\qquad Z=\ell^{7/2}e^{-\mathfrak a/\ell}/B,\qquad
 E\le 2H\frac{q^2 U^2[\mu^2+(U+B_*)^2]}{4\pi^2\delta},
$$
with zero assigned at $\ell=0$.

Hölder followed by the angular identity gives
$$
 \mathbb E[W\ell^2 e^{-4\mathfrak a/(7\ell)}]
 \le(\mathbb E Z)^{4/7}\big(\mathbb E[B^{4/3}W^{7/3}]\big)^{3/7}
 \le(\mathbb E Z)^{4/7}b_2^{2/7}(1.28)^{3/7}.
$$
For the last inequality use concavity of the power $2/3$ in the probability measure proportional to $W^{7/3}$. The weighted norm of $\ell$ is at least $(\sqrt{1.3}(1-\varepsilon)-.0011)R$ by the triangle inequality. Its weighted mean is at most $\sqrt{1.3}(1+\varepsilon)R$. Hence $e^{-z}\ge1-z$ gives
$$
 \mathbb E Z\ge\frac{R^{7/2}}{\sqrt{b_2}(1.28)^{3/4}}
 \left[(\sqrt{1.3}(1-\varepsilon)-.0011)^2
    -\frac{4\mathfrak a\sqrt{1.3}(1+\varepsilon)}{7R}\right]^{7/4}.
$$

On the selected cylinders the initial longitudinal momentum has magnitude at least $\delta L$. As the mass decreases and $|F(T)|\le L+B_*\le1.01 L$, the endpoint frequency ratio is at most $1+1.01/\delta<510$. Using $D(t_0)\le Q_+(t_0)<14000$ in the [covariance comparison](../HDBLAST_INITIAL_STATE_20261213/logshell.md) therefore yields
$$
 \sqrt{D(T)}\ge\sqrt G-\sqrt E-\sqrt{510(14000)}.
$$
This comparison does not reset any quantum state in the evolution. The [rational checks](mixed.py) place this lower bound above the square root of the last column in every row, contradicting $D(T)\le Q_+(T)$. This excludes the proposed hit and proves the claimed ceilings. The calculation does not bound the energy in omitted spatial modes, fluid motion or irreversible heating.
