# When the escaping heat gravitates

[Study](README.md) · [Emission law](heat.md) · [Wall model](../HDBLAST_COUPLING_20270101/response.md) · [Numerical checks](feedback.py)

**The expansion rate can hide a large change in the visible radiation.** Open one thermal continuum at wall time 228 with unit transmission and unlimited bandwidth. Allow the expansion and the gravitational mass at the wall to respond. In a local calculation with no radiation returning before the cut, the time at which $H=.01$ shifts by just $0.139$ from $274.105$. The bulk contribution then accounts for **99.81%** of the expansion constraint. Only **0.877%** of the reference comoving visible entropy remains. Treating the same cut as the beginning of an ordinary visible radiation era would fail this test.

## Local equations at a symmetric wall

Take the same late interval and [earlier length calibration](../HDBLAST_STATE_TEST_20270101/state.csv) as in the [fixed expansion test](heat.md), with $\tau=.00343$, $X=2$ and $\ell=4.24428\times10^6$. Keep both faces identical, with tuned tension, radius $R=2e^N$, $H=\dot N$ and $z=1/R$. Dots use proper time in units of the bulk length $L$. The incident pulse has ended. The [original field and spring](../HDBLAST_COUPLING_20270101/response.md) remain dynamical. With $V=.039\tanh^2(\phi/.03)$, $\gamma=10$, $\Gamma=.05$ and $M=\tau F^2/(2\gamma)$,

$$
 \dot\phi=v,\qquad \dot v=F-(3H+\Gamma)v-V_\phi,
 \qquad \tau\dot F=-\gamma v-F,
$$

$$
 \rho=r+v^2/2+V+M,\qquad p=r/3+v^2/2-V-M.
$$

Use $J\ge0$ for the combined power emitted per proper area in wall units and $P$ for the corresponding normal stress in the same units. With $n$ the normal toward increasing radius on either side and $u$ the wall velocity, $J=\kappa_5^2 L^2 T_{un}/3$ and $P=\kappa_5^2 L^2 T_{nn}/3$ for the matter stress **on one face**. This accounts for the two faces because $T_{un}$ is half the total physical emission and $\kappa_5^2=L^3/\ell^2$. These conventions correspond to $J_U=-J/2$ and $P_U=P/2$ in the [earlier local transport equations](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_OBLIQUE_TRANSPORT_20261226/geometry.md) in bulk units.

Prescribe the angular distribution at the wall. For the thermal half-space $P/J=3\pi/16$. For an independent stress comparison prescribe a radial stream with $P/J=1$ while keeping the same flux law at a given $r$. The angular ratio follows from the velocity moments in [the emission calculation](heat.md). Write $f$ for its thermal cutoff function. With $g_\rho=106.75$,

$$
 J=4\epsilon\beta (TL)r f(\Omega/T),\quad
 \beta=\frac{15\zeta(5)}{\pi^5g_\rho},\quad
 TL=\sqrt\ell\left(\frac{180r}{\pi^2g_\rho}\right)^{1/4}.
$$

The heat deposited by the field and spring still enters the wall bath. Adding their energy equations gives

$$
 \dot r+4Hr=F^2/\gamma+\Gamma v^2-J,
 \qquad \dot\rho+3H(\rho+p)=-J.
$$

For the gravitational response let $U=m/R^4$ denote the generalized bulk mass contribution at the wall, which can include matter as well as Weyl curvature. The spatial junction condition fixes

$$
 E=H^2+z^2=\rho(2+\rho)+U .
$$

To derive the acceleration equation use dimensionless extrinsic curvature $K$ in units of $1/L$. The reflection-symmetric junction gives $K^t{}_t=1-2\rho-3p$ and $K^i{}_j=(1+\rho)\delta^i_j$. Reversing the normal flips both. The contracted Gauss equation and the bulk Einstein equation with cosmological constant $-6/L^2$ give

$$
 6(\dot H+2H^2+z^2)=L^2\,{}^{(4)}\!\mathcal R
 =-12-6P+(\operatorname{tr} K)^2-\operatorname{tr}(K^2)
 =-12-6P+6(1+\rho)(2-\rho-3p).
$$

Substituting the constraint, then differentiating it using continuity and $\dot z=-Hz$, yields

$$
 \dot H=z^2-2U-(1+\rho)(3v^2+4r)-P,
 \qquad
 \dot U+4HU=2(1+\rho)J-2HP .
$$

Thus the emitted energy partly replaces the fading wall term in $E$. For low density and small $H$, the leading loss $-2J$ in the derivative of $2r$ cancels the leading $+2J$ in the derivative of $U$. The pressure correction depends on direction even at fixed emitted power.

## A new cut for each history

Start on the old trajectory at $t_a=228$, $H_a\simeq.1288603$, $r_a\simeq.00826831$. Set $U_a=m_a/R_a^4$ with $m_a\simeq.9336465$. Stop each evolution at its first downward crossing of $H=.01$. The table gives the normalized comoving energy $u_c=e^{4(N_c-N_a)}r_c/r_a$. The fixed column uses the original trajectory and original cut, with the same emission law and residual heating. The filtered rows impose $\Omega L=1/\tau$ on the escape path as an added assumption.

| Band | Stress | $\epsilon$ | New cut time | Fixed $u_c$ | New $u_c$ | $U/E$ | $2r/E$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Closed | — | 0 | 274.10504 | 1.000000 | 1.000000 | $<10^{-108}$ | .999975 |
| Full | Angular | .0001 | 274.10482 | .998472 | .998472 | .001497 | .998478 |
| Full | Angular | .001 | 274.10290 | .984852 | .984852 | .014847 | .985129 |
| Full | Angular | 1 | 273.96602 | .00184781 | .00180864 | .998092 | .001908 |
| Full | Radial | 1 | 273.85428 | .00184781 | .00178055 | .998043 | .001957 |
| Filtered | Angular | 1 | 274.01705 | .394845 | .396738 | .600567 | .399429 |
| Filtered | Radial | 1 | 273.95467 | .394845 | .398083 | .597273 | .402723 |

The last columns omit $\rho^2/E$ and the remaining field and spring contributions. If all retained radiation is visible, with unchanged thermal degrees of freedom, set $q=u_c/u_{c,\epsilon=0}$. The comoving visible entropy ratio is $q^{3/4}$. The [entropy ruler](../HDBLAST_COUPLING_20270101/scales.md) uses $C\propto e^{N_c}r_c^{1/4}$, so its ratio would be $q^{1/4}$ if visible entropy were conserved thereafter. At full transmission the angular example gives entropy and ruler ratios of **.00877 and .20622** for the full band and **.49989 and .79364** for the filtered band. This compares conversion factors at the same chosen length. A new pivot fit and a cosmology with the additional bulk gravity would be needed to interpret them.

## The limit of the no-return assumption

The equations enforce local gravity and energy balance for prescribed moments. They omit the transport that determines those moments. In particular, free streaming at arbitrarily shallow angles can give prompt re-entry. Let $b$ be Gaussian normal distance into an interior. A null ray launched with unit local energy and small inward cosine $c$ has initial $db/dt=c$. At tangency the geodesic equation gives $d^2 b/dt^2=-3(\rho+p)$ from the junction curvature with the inward normal. For a smooth one-sided geometry,

$$
 b(t_0+\Delta t)=c\Delta t-\tfrac32(\rho+p)_0\Delta t^2
 +O(c\Delta t^2+\Delta t^3).
$$

Here $t_0$ is any smooth launch time during emission. When $\rho+p>0$, sufficiently grazing rays can meet the wall again on a time scale proportional to $c$. The [first returns](return.md) calculation examines this issue in a planar approximation. The no-return condition here is a trial boundary prescription. A collisionless angular calculation must propagate the emitted distribution and account for incoming flux, pressure and the wall's response to returning rays. This local calculation supplies no global bulk solution or bound on the retained entropy with re-entry.

Run `python3 -IB feedback.py` beside [heat.py](heat.py) and its two sibling studies. The program starts from the previous Radau trajectory, setting the initial $H$ by the positive constraint root within $2\times10^{-10}$ of the integrated value. A Radau evolution of $H,r,U$ checks the relative Friedmann residual below $2\times10^{-9}$. A separate LSODA evolution of the comoving densities uses the constraint root throughout. It checks the cut time, expansion gain, retained energy and both fractions to relative tolerance $4\times10^{-8}$ or absolute tolerance $10^{-12}$. A DOP853 evolution rechecks cooling on the prescribed history. These are numerical consistency checks.
