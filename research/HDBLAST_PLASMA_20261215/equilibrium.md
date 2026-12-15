# Can the decay products equilibrate on their own?

**The single reaction cannot supply the earlier zero-chemical-potential bath by itself.** Every disappearance of one heavy fermion supplies one lepton and one Higgs particle. The reverse removes one of each. With initially empty sectors, their counts stay equal. A gas of massless leptons and Higgs particles at a common temperature and zero chemical potentials would have **nine leptons per four Higgs particles**.

Even allowing chemical potentials leaves a second test. If the available energy is too small, the Higgs thermal distribution cannot hold all the particles. Still lower energies violate Fermi statistics even for a gas out of equilibrium.

## What is held fixed?

Use natural units and pool particles and antiparticles of each species, with zero net charge and equal conjugate distributions. Count $g_N=640$ heavy fermion states at mass $M=0.01m$, $g_L=12$ massless lepton doublet states and $g_H=4$ massless Higgs states. The mass $m$ belongs to the emitting field. Take only $N\leftrightarrow L+H$ for changes in the three populations, apart from the field injecting $N$. At each instant freeze expansion and injection and allow all states with the given energy density $U$ and conserved counts per physical volume

$$
C=n_N+n_L=n_N+n_H .
$$

The reaction conserves both sums separately. We let the relative amounts of heavy particles and daughters change. The available energy includes their rest energy and excludes the field and hidden fluid. This gives the most freedom consistent with the counts and ideal statistics. Real collision kinematics, protected flavour combinations or additional conserved quantities can further restrict the result.

For a common temperature $T$, put $\ell=\mu_L/T$, $b=\mu_H/T\le 0$ and $\mu_N/T=\ell+b$. These are multipliers for the two total counts, with the same sign for conjugate states. A charge asymmetry would require additional multipliers. The ideal gas distributions are

$$
f_i(p)=\frac{1}{\exp(E_i/T-\mu_i/T)\pm 1},
\qquad
(n_i,\rho_i)=\frac{g_i}{2\pi^2}\int_0^\infty p^2(1,E_i)f_i(p)\,dp ,
$$

with $E_i=\sqrt{p^2+m_i^2}$ and the plus sign for fermions. At $\ell=b=0$, $n_L/n_H=(3/4)g_L/g_H=9/4$ for every $T>0$. Elastic kinetic equilibration alone leaves the count problem intact.

## Two energy thresholds at each count

**1. Minimum for any distribution.** Each unit of $C$ requires one fermion. Fill the lowest available states of both species up to a common Fermi energy $E_F$. Write $p_F=\sqrt{\max(E_F^2-M^2,0)}$. Then

$$
6\pi^2 C=g_L E_F^3+g_N p_F^3,\qquad
U_F(C)=\frac{g_L E_F^4}{8\pi^2}
+\frac{g_N}{2\pi^2}\int_0^{p_F}p^2\sqrt{p^2+M^2}\,dp .
$$

Moving a fermion from a higher energy to an empty lower state lowers $U$. This establishes the lower bound independently of kinetic equilibrium. The requisite Higgs population can approach zero energy cost in the ideal soft limit. For $U<U_F$ there is no admissible occupation, even with inverse decays.

**2. Minimum for a thermal distribution without an extra soft population.** Define $h=g_H\zeta(3)/\pi^2=0.48717531$. At fixed $T$ the largest thermal Higgs count is $hT^3$ at $b=0$. For each $b\le0$, equality of the thermal counts uniquely fixes $\ell(b)$, increasing with $b$. Thus $n_N+n_L$ on this branch increases from zero to

$$
C_*(T)=n_N(T,\ell_*)+hT^3,
\qquad
\frac{n_L(T,\ell_*)}{T^3}=h,
\qquad
\ell_*=-0.866472706 .
$$

Here the second argument of each density is the dimensionless multiplier. The function $C_*(T)$ is strictly increasing from zero to infinity. Invert it at the injected $C$ to obtain $T_*$ and set

$$
U_*(C)=\rho_N(T_*,\ell_*)+\rho_L(T_*,\ell_*)+\frac{g_H\pi^2 T_*^4}{30}.
$$

For $T<T_*$ the formal equilibrium has $b=0$ and $\ell>\ell_*$, with $n_N+n_L=C$. The missing Higgs count is $n_{0,H}=n_L-hT^3$. In the thermodynamic idealization, a population concentrated at arbitrarily small momenta carries this excess at vanishing energy and entropy cost per volume. This is the formal Bose condensation criterion. It does **not** establish that a massless scalar zero mode is dynamically accessible or that a physical Higgs condensate forms. In particular, an on-shell massive parent of finite energy cannot emit a daughter at exactly zero energy. Scattering, finite volume, thermal masses and gauge interactions can change the physics.

To see why the temperature criterion is also an energy criterion, maximize $s-U/T$ at the fixed counts, where $s$ is the ideal quantum entropy density. The entropy per state is $-f\log f-(1-f)\log(1-f)$ for fermions and $(1+f)\log(1+f)-f\log f$ for bosons. Strict concavity gives the distributions above for finite momenta. A soft excess can occur only where its multiplier $b$ vanishes. For $T_1<T_2$, adding the two maximizing inequalities gives

$$
(1/T_1-1/T_2)(U_2-U_1)>0
$$

because the finite-momentum distributions at distinct temperatures differ. The branches join continuously. At low $T$ the fermions approach the common filled sea and $U\to U_F$. At high $T$ both daughter gases become dilute at fixed $C$, while $n_N/C\to0$ because its fugacity is the product of the two small fugacities. Then $U\sim 6CT$. Thus the classification at fixed $C$ is unique.

| Energy | Ideal equilibrium at the specified counts |
|---|---|
| $U\ge U_*$ | Smooth thermal populations, including the saturation boundary |
| $U_F<U<U_*$ | A thermal component plus the formal soft excess |
| $U=U_F$ | Zero-temperature limiting state |
| $U<U_F$ | No state consistent with Pauli exclusion |

A smooth **nonthermal** distribution can exist between the thresholds. The soft excess criterion applies only to the constrained entropy maximum.

## Testing the earlier injection histories

Use the [prior one-way histories](../HDBLAST_PORTAL_20261215/history.csv) at the imposed start $H/\Gamma_0=20$, an empty initial gas, $a=e^n$ and $a_i=1$. The [seed](../HDBLAST_SEQUENCE_20261215/late.csv) has case 0-16384, stretch 1, $q_0=1/3$ and the sweep model. Write $D_0=3M_{\rm Pl}^2\Gamma_0^2/m^4=160\beta/(8\pi^2)$ with reduced Planck mass, $W=400$ times the seed hidden fraction and $S_i=400-W$. In the prior normalization, $Y$ is the comoving nonhidden energy and $S$ is its field component. Recover $Y=BW/\Delta$ and $S=Y$ times the tabulated field fraction with $\Delta$ the excess column and $B=(4/7)10.75(10.75/106.75)^{1/3}$. The field is pressureless and injects each heavy particle at energy $m/2$. Its comoving rest energy is proportional to $S/a$. Hence

$$
\frac{a^3 C}{m^3}=2D_0(S_i-S/a),\qquad
\frac{U}{m^4}=\frac{D_0(Y-S)}{a^4}.
$$

This use of the excess column simply undoes a normalization. It gives no prediction of an observable radiation excess for the closed gas.

The [384 snapshots](equilibrium.csv) omit the empty initial instant. Each is a separate fixed-count comparison with a one-way calculation that omitted daughter statistics. The labels do not describe a time evolution computed using the constrained equilibrium.

| Fractional width $\eta$ | Soft samples | Smooth samples | Samples below the floor | First sample beyond the soft regime |
|---|---:|---:|---:|---|
| $10^{-10}$ | 76 | 20 | 0 | Smooth at $n=9.625$ |
| $10^{-8}$ | 54 | 0 | 42 | Below the floor at $n=6.875$ |
| $10^{-6}$ | 48 | 0 | 48 | Below the floor at $n=6.125$ |
| $10^{-4}$ | 47 | 0 | 49 | Below the floor at $n=6.000$ |

The spacing is 0.125 e-fold. For instance, at $\eta=10^{-10}$ and $n=9.5$, $U/U_*=0.98844$ and 1.73% of the hypothetical Higgs count is in the soft excess. At $n=9.625$, $U/U_*=1.07457$ and a smooth distribution with $\ell=-1.06145$, $b=-0.14735$ is available. It still requires nonzero chemical potentials.

## What must change after depletion?

After full depletion of both the field and the heavy gas, the retained count is $\mathcal C=a^3 C/m^3=2 D_0 S_i=2394.19778$. With the daughters alone, the two criteria have the same scaling

$$
U\ge c\,C^{4/3},\qquad Y\ge c\,\mathcal C^{4/3}/D_0 .
$$

The Fermi bound has $c_F=(3/4)(6\pi^2/g_L)^{1/3}=1.27688$, requiring $Y\ge13660.73$. For a smooth thermal gas, $c_*=[\rho_L(T,\ell_*)/T^4+g_H\pi^2/30]/h^{4/3}=7.33602$, requiring $Y\ge78484.40$. Both bounds persist under subsequent free radiation redshift.

The [endpoint comparison](threshold.csv) holds $Y$ fixed at each of the [12 earlier runs](../HDBLAST_PORTAL_20261215/runs.csv) with 128 steps per e-fold. Suppose a process reduces both counts equally, leaving the same energy in the two massless gases. For either threshold $Y_t$, the minimum fractional reduction per count is $\max(0,1-(Y/Y_t)^{3/4})$. In the one-way example at $\eta=10^{-6}$, $Y=5033.63$. This would require at least **52.71%** reduction for the Fermi bound and **87.26%** for smooth thermal equilibrium.

These are counterfactual comparisons. The reversible calculations already assume a much larger equilibrated bath. Their $Y$ values test what an isolated pair of gases could support at the same energy. They need not obey the isolated counts. Small differences, such as the 0.48% energy shortfall of the $\eta=10^{-8}$ thermal example relative to the Fermi bound, should be interpreted with the [grid sensitivity](../HDBLAST_PORTAL_20261215/grids.csv) in mind. A different expansion history, retained heavy matter, energy transfer to other sectors or unequal count changes requires a new calculation.

The earlier ideal bath at $g_*=106.75$ gives a distinct count comparison. At the same endpoint energy, the zero-chemical-potential populations relative to the injected count are

$$
r_H=\frac{h}{\mathcal C}\left(\frac{30D_0Y}{\pi^2g_*}\right)^{3/4},\qquad
r_L=\frac{9}{4}r_H.
$$

They range from **1.86% to 19.82% for Higgs particles** and **4.18% to 44.60% for leptons** across the twelve energies. Only processes that change the two total counts can connect the injected populations to this particular bath. The ratios specify the required final inventory. They cannot measure reaction rates or the number of individual scatterings.

## Reproduction

Run the following command from this directory.

~~~sh
python3 -I -B equilibrium.py
~~~

The [script](equilibrium.py) reads the three linked input tables. It solves for the temperature at fixed multipliers and count, then inverts the energy along the appropriate branch. Gauss–Legendre integration uses $t^2=(E-m_i)/T$ and ends at $E/T=\max(m_i/T,\mu_i/T)+64$. All snapshots are compared at orders 192 and 320 and checked against both output tables with relative tolerance $2\times10^{-8}$ and absolute tolerance $2\times10^{-11}$. These tolerances concern numerical replay. They do not capture input or model uncertainty. Add the flag --write to regenerate both outputs.

In [equilibrium.csv](equilibrium.csv), densities are divided by the indicated power of $M$ and temperatures by $M$. The two energy ratios are $U/U_*$ and $U_F/U$ respectively. The last two shares are $n_L/C$ and $n_{0,H}/n_H$. Empty entries mean there is no solution. In [threshold.csv](threshold.csv), the last two columns report $r_L$ and $r_H$ respectively.
