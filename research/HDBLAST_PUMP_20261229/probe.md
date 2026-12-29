# Can a short local measurement look thermal?

[Detector responses](probe.csv) · [Code](probe.py) · [Start of observation](start.csv) · [Dynamics and units](action.md)

**Seven gap settings nearly agree on a temperature that the energy budget rules out.** In the reference B run at $g=6$, fitting each detector response to an initially thermal field on the simulated pump trajectory gives conformal temperatures between 1.00366 and 1.00413. Every fit needs more than 4.50 units of field energy at the start of the observation. The available energy of pump and field combined is only 3.12515.

This inconsistency is conditional on the pump history and the assumed preparation. A different preparation can change the pump. At $g=10$ that change even reverses which of two preparations gives more clicks.

## One worldline and two comparisons

A comoving two-level Unruh–DeWitt detector samples the field at one angular position from $R=3.05$ to $4$. Start conformal time at zero at the smaller radius and let $L$ be the elapsed conformal time. Set the proper gap to $\Omega/R(\tau)$, giving phase $\Omega\eta$. This requires a controlled clock. For unit transition matrix element and weak coupling $\lambda$, the leading excitation amplitude operator, up to an overall phase, is

$$
 \lambda\int_0^L s(\eta)e^{i\Omega\eta}\,R\chi(\eta,\mathbf y)\,d\eta,\qquad
 s(\eta)=\sin^4(\pi\eta/L).
$$

The switch vanishes outside this interval. The factor $R$ comes from $d\tau=R\,d\eta$. Use the angular-average normalization of the [model](action.md). The sum of squared harmonics at a point is $n^2$ by rotational invariance and normalization. Keeping complete multiplets makes the response independent of $\mathbf y$. The cutoff limits spatial resolution. This probe needs no projection onto a global standing wave. Its switching, gap control and possible backreaction are external to the shell energy accounting.

The **prescribed pump** test evolves each input through the same $x(\eta)$ reconstructed from the actual run. This isolates the effect of changing the initial quantum state. All initial counts refer to $\omega_n(0)=\sqrt{n^2+g^2x(0)^2}$.

* The actual field is the pure squeezed output from the initially empty launch.
* Dephasing averages the number phase of each multiplet. It preserves the count distribution and removes the anomalous two-point function.
* The Gibbs input has independent Bose occupations $N_n=(e^{\beta\omega_n(0)}-1)^{-1}$, with $\sum_n n^2\omega_n(0)N_n=E(0)$.
* The vacuum input starts empty in the same instantaneous basis. Its response includes switching and subsequent pump evolution.

The **self-consistent** test repeats the dephased and Gibbs calculations with each state's own pump reaction. Both start with the same $x,p,E$ as the actual run. The [conserved total](action.md) then gives the same round geometry and observation interval. All three states evolve without a reset. Our vacuum comparison uses only the prescribed trajectory because replacing the initial state by vacuum removes energy. A [separate vacuum test](forks.csv) increases the pump momentum magnitude to replace this energy.

## How large is the effect?

The table gives excitation coefficients $U$ in $\Pr(\mathrm{click})=\lambda^2 U+O(\lambda^4)$ for reference B at $h=\Omega L=5$. Columns through Gibbs use the actual pump. The last two allow the pump to respond.

| $g$ | Actual | Vacuum | Dephased | Gibbs | Own pump, dephased | Own pump, Gibbs |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.30590034 | 0.30581325 | 0.30581529 | 0.30581835 | 0.30581525 | 0.30581832 |
| 3 | 0.30361656 | 0.30311504 | 0.30318849 | 0.30322716 | 0.30316923 | 0.30320874 |
| 6 | 0.29916166 | 0.29845272 | 0.29877187 | 0.29878224 | 0.29836342 | 0.29837627 |
| 10 | 0.30001485 | 0.29975645 | 0.30018647 | 0.30018770 | 0.29969349 | 0.29969534 |

At $g=6$ the actual excess over vacuum is 2.15 times the Gibbs excess on the prescribed pump. Yet the full coefficients differ by only 0.127% relative to Gibbs. The vacuum contribution still produces shot noise. At $g=10$ the actual response is 0.0576% below Gibbs with a common pump and 0.107% above it when the Gibbs field drives its own pump.

## Two-point calculation

Along any one trajectory evolve $u_n''+\omega_n^2u_n=0$ from $u_n(0)=1/\sqrt{2\omega_n(0)}$ and $u_n'(0)=-i\omega_n(0)u_n(0)$. Write the actual normalized mode as $a_nu_n+b_n\bar u_n$. For [stored ratios](modes.csv) $z_n$ in the frequency-$n$ basis, with $\omega=\omega_n(0)$,

$$
 (a_n,b_n)=
 \frac{(\omega+n+(\omega-n)z_n,\ \omega-n+(\omega+n)z_n)}
 {2\sqrt{\omega n(1-|z_n|^2)}} .
$$

Suppress the mode index in the integrals $I=\int_0^L s e^{i\Omega\eta}u\,d\eta$ and $J=\int_0^L s e^{i\Omega\eta}\bar u\,d\eta$. The coefficient is the expectation of the squared transition amplitude. With $V_0=\sum n^2|J|^2$ and $W_n=n^2(|I|^2+|J|^2)$ this gives

$$
 U_{\rm actual}=\sum_n n^2|\bar a J+\bar b I|^2,\qquad
 U_{\rm diagonal}=V_0+\sum_n W_n N_n,\qquad
 U_{\rm actual}-U_{\rm dephased}
 =2\sum_n n^2\operatorname{Re}(a\bar b I\bar J).
$$

The last identity uses $N_n=|b_n|^2$ and a common pump. For an initially excited detector, replace $(I,J)$ by $(\bar J,\bar I)$ to get the downward coefficient $D$. The difference $D-U=\sum_n n^2(|I|^2-|J|^2)$ depends only on the trajectory. Thus measuring both directions at a fixed gap adds a consistency check with that trajectory.

The scan uses $\Omega=1$ and $h=1,3,5,7,9,11$. The naive inverse temperature $\log(D/U)/\Omega$ for B at $g=6,h=5$ is 0.08819. Even the prescribed Gibbs input gives 0.08823, far from its initial $\beta=1.21787$. Detailed balance needs assumptions about stationarity and frequency resolution that fail here.

For a finite-window calibration, vary the **initial** Gibbs temperature $T=1/\beta$ at fixed pump. The expression for $U_{\rm diagonal}$ increases strictly from $V_0$ as $T$ rises whenever any $W_n>0$. Solve for the temperature giving $U_{\rm actual}$, then compute its required energy $\sum n^2\omega_n(0)N_n$. The columns fitted_T and fitted_E record this inversion. At $g=6,h=5$ the B fit gives 4.50650 against actual initial field energy 1.71448. Replacing the state while prescribing its pump can require external work. These fitted energies test the interpretation of the initial state. They give no heat measurement during production.

There is a simple limit in which all gaps carry the same state information. Hold $M$ and $h$ fixed as $L\to0$, and set $S(h)=\int_0^1\sin^4(\pi t)e^{iht}\,dt$. Each of $I,J$ starts with $LS(h)/\sqrt{2\omega(0)}$. Consequently

$$
 U_{\rm actual}-V_0=L^2|S(h)|^2\Delta(0)+O_M(L^3).
$$

To leading order every gap with $S(h)\ne0$ tests one field variance. This illustrates why nearly equal fits can be misleading. The expansion lacks uniform control at large cutoff. The reported values use the full mode evolution.

## What it would take to tell the states apart

With equal prior probabilities, one click or no click distinguishes two coefficients $A<B$ with success $1/2+\lambda^2(B-A)/2+O(\lambda^4)$. For $m$ independent fresh preparations in the limit $\lambda\to0$ at fixed $s_*=m\lambda^2$, the click total approaches a Poisson variable of mean $s_*A$ or $s_*B$. The likelihood threshold and optimal error for this count are

$$
 k=\left\lfloor\frac{s_*(B-A)}{\log(B/A)}\right\rfloor,\qquad
 P_{\rm err}=\tfrac12\left[\Pr_{s_* A}(K>k)+\Pr_{s_* B}(K\le k)\right].
$$

The exposure_05 column solves for 5% error against prescribed Gibbs and own_exposure_05 does the same against self-consistent Gibbs. The Poisson affinity is $\exp[-s_*(\sqrt B-\sqrt A)^2/2]$. For affinity $c$, the bounds $(1-\sqrt{1-c^2})/2\le P_{\rm err}\le c/2$ bracket the numerical inversion by Cauchy–Schwarz and the geometric mean bound on overlap.

For B at $g=6$ the prescribed comparison needs $s_*\simeq 2.25\times10^7$ at $h=5$. Raising $h$ to 11 improves the fractional contrast but increases the required exposure to $4.61\times10^7$ as clicks become rarer. With each field driving its pump the least exposure among the seven settings is about $4.43\times10^6$ at $h=3$. These are ideal repeated experiments with known parameters. Simultaneous probes of the same finite field need a correlation analysis.

## Reproduction

Run **python3 -IB probe.py** with NumPy and SciPy. Add **--write** to rebuild [probe.csv](probe.csv) from [start.csv](start.csv) and [modes.csv](modes.csv) after generating [forks.csv](forks.csv) for endpoint checks. The code evolves the pump and a normalized basis together. Put $\theta'=\omega$, $\theta(0)=0$ and write $u=(A e^{-i\theta}+B e^{i\theta})/\sqrt{2\omega}$. Starting from $(1,0)$, evolve

$$
 A'=\frac{\omega'}{2\omega}e^{2i\theta}B,\qquad
 B'=\frac{\omega'}{2\omega}e^{-2i\theta}A.
$$

These equations specify $u'=-i\sqrt{\omega/2}(A e^{-i\theta}-B e^{i\theta})$. For the actual field use the variance $|au+b\bar u|^2$. For each diagonal control use $(1+2N)|u|^2$ in the reaction. The integration checks the Wronskian, $H$, the actual endpoint and both response identities.

For a free mode the two integrals reduce to the Fourier transform of $\sin^4$ at $(\Omega\mp n)L$. The code tests both signs by direct quadrature. In the uncut free theory with $L<2\pi$, extend $f=s e^{i\Omega\eta}$ by zero to one period. Parseval gives $D-U=\pi\int_0^{2\pi}\bar f(-i f')\,d\eta=35\pi h/128$. A sum through 8192 at $L=0.1$ checks this normalization. The driven, truncated calculation uses its own finite commutator.

The two DOP853 runs use relative tolerances $10^{-11}$ and $2\times10^{-13}$, absolute tolerances one hundredth as large, and Gauss–Legendre orders $56+\lceil L(M+|g|\sqrt{2H})\rceil$ and 21 higher. The largest relative response change was below $2\times10^{-11}$. The code also integrates the actual modes directly and uses Simpson quadrature with 4096 subintervals for reference B at $g=6,10$. Endpoint checks compare all 96 pump trajectories with the [moment method](forks.py).

The 224 settings cover two sources, four couplings, seven gaps and four grids. For $g=6$ all 56 fitted energies lie between 4.505 and 4.516 while every $H<3.126$. For $g=10$ the reversal persists in all 56 settings. Against 320 cells and 256 levels, switching to 128 or 512 levels changes the actual excitation coefficient by less than 0.0074% and fitted energy by less than 0.153%. Exposure against self-consistent Gibbs changes by up to 3.79%. Doubling the radial resolution changes all three by less than 0.00034%. These comparisons quantify finite-grid sensitivity. They provide no continuum guarantee.
