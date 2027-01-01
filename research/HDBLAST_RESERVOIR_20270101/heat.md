# How much heat can escape into the bulk?

[Directional junction](../HDBLAST_COUPLING_20270101/junction.md) · [Wall history](../HDBLAST_COUPLING_20270101/response.md) · [Refitted state](../HDBLAST_STATE_TEST_20270101/README.md) · [Numerical checks](heat.py)

**The number of open modes matters.** A single thermal line spread over the complete shell gives a negligible flux at the pivot. Opening one bosonic channel for each allowed tangential momentum instead gives 3.45% of the radiation dilution rate there and 530% at the final cut. A cooling calculation below lets the temperature fall and tests how much of the radiation could remain on the prescribed expansion history.

## From a populated port to power

The ideal circulator has $b_B=a_D$. A thermal input at the bath port $D$ therefore sends real energy out of the wall through the bulk port $B$, even at zero mean amplitude. Assume stationary, flux-normalized propagating modes locally, zero chemical potential and a vacuum subtraction. Take the incident bulk state to contain no incoming thermal power and ignore any later re-entry. The calculation concerns mean thermal emission. It omits switching, vacuum polarization and gravitational particle creation. A quantum covariance for a field mode alone does not specify any of these port occupations.

Use $\hbar=c=k_B=1$ and wall-frame energies. The physical three-area is $A=2\pi^2(RL)^3$, the physical expansion rate is $H/L$, and the [radiation conversion](../HDBLAST_COUPLING_20270101/scales.md) gives

$$
 \rho_r=\frac{\pi^2g_\rho}{30}T^4=\frac{6\ell^2}{L^4}r,
 \qquad TL=\left(\frac{180r}{\pi^2g_\rho}\right)^{1/4}\sqrt{\ell}.
$$

Assume $g_\rho=106.75$ throughout. Count one independent outgoing combination. A normalized symmetric mode split between two faces has the same total power. Two independent equally populated copies would double it.

* **One homogeneous radial line.** With unit transmission the one-way power is $\int_0^\infty d\omega\,\omega n_T(\omega)/(2\pi)=\pi T^2/12$, where $n_T=(e^{\omega/T}-1)^{-1}$. Divide by $A$ for flux. This assumes the usual gapless line density of states. It gives no justification for a global thermalized mode on an expanding shell.
* **A continuum in four spatial dimensions.** For each $\omega$, open the same line for every three-momentum $|\mathbf p_\parallel|<\omega$ tangent to the wall. The number per area is $\omega^3/(6\pi^2)$ by the volume of the ball divided by $(2\pi)^3$. This assumes a locally flat half-space of massless propagating states, unit energy transmission below a sharp cutoff $\Omega$, and full thermal occupation of the corresponding inputs. A constant power transmission $\epsilon$ multiplies the answer.

In the second example the flux and its ratio to expansion dilution are

$$
 \mathcal F=\frac{\epsilon}{12\pi^3}\int_0^\Omega \omega^4 n_T(\omega)\,d\omega
 =\epsilon\frac{2\zeta(5)}{\pi^3}T^5 f(\Omega/T),
 \qquad f(y)=\frac{1}{24\zeta(5)}\int_0^y\frac{x^4\,dx}{e^x-1}.
$$

$$
 \frac{\mathcal F}{4(H/L)\rho_r}=\epsilon \beta\frac{TL}{H} f(\Omega/T),
 \qquad \beta=\frac{15\zeta(5)}{\pi^5g_\rho}.
$$

Equivalently the half-space angular integral of normal velocity is $4\pi\int_0^{\pi/2}\cos\theta\sin^2\theta\,d\theta=4\pi/3$. This factor already counts the outward hemisphere. The normal pressure of the emerging radiation is also fixed in this model. Its angular factor has one extra power of the normal velocity, giving

$$
 \frac{P_{nn}}{\mathcal F}
 =\frac{4\pi\int_0^{\pi/2}\cos^2\theta\sin^2\theta\,d\theta}{4\pi/3}
 =\frac{3\pi}{16}.
$$

This ratio is one for a strictly radial null stream. A radial null-dust metric fed the same escaping power would therefore give the wrong local normal stress for the angular continuum. With a fixed thermal population and a single such continuum, unit transmission gives an upper bound for passive filtering. The junction alone supplies no positive lower bound for the number of thermal channels.

## Two points on the reference trajectory

Use $\tau=.00343$, $X=2$, $\lambda=1$ from the [completely positive example](../HDBLAST_STATE_TEST_20270101/state.csv), with $\ell=4.24428\times10^6$. At the pivot $H=(pL)/X$ using the preparation momentum in that table, with $k_*=.05$ per Mpc and $R=k_* C\sqrt\ell/H$ from the [length test](../HDBLAST_COUPLING_20270101/scales.csv). The cut is at $H=.01$. Entries in the last three columns divide the emitted flux by $4(H/L)\rho_r$ evaluated on the original zero-return history, with $\epsilon=1$.

| Epoch | $TL$ | $R$ | Single line | Continuum | Continuum with $\Omega L=1/\tau$ |
|---|---:|---:|---:|---:|---:|
| Pivot | 20.4025 | 39,429 | $1.31\times10^{-20}$ | .034454 | .034405 |
| Cut | 111.376 | $2.43\times10^{28}$ | $5.27\times10^{-92}$ | 5.30293 | .762193 |

The sharp filter is an extra assumption. The spring acts on the mechanical path while the ideal bath-to-bulk path bypasses it. The scale $1/\tau\simeq291.55$ is used only for comparison. The thermalization mechanism remains unspecified.

## Cooling with fixed expansion and heating

For a separate late-time test, delay opening the continuum until wall time $t_a=228$ in units of $L$, after the accelerated interval ends at $226.035$. At opening $T_aL=399.399$. Use the previous $N(t)$ and heat injection $Q(t)=F^2/\gamma+\Gamma v^2$ after source shutoff, where $F$ is the spring force. End at the original $t_c=274.105$. Allow the bath temperature in the emission law to change by solving

$$
 \dot r+4Hr=Q-\frac{L^5}{6\ell^2}\mathcal F.
$$

Write $u=e^{4(N-N_a)}r/r_a$ for normalized comoving radiation energy and $\mathcal T(t)=T_a L e^{N_a-N(t)}$. The temperature obeys $TL=\mathcal T(t)u^{1/4}$. Initially $u=1$. With $Q$ set to zero, $z=u^{-1/4}$ satisfies

$$
 \dot z=\epsilon \beta \mathcal T(t) f\!\left(\frac{\Omega L\,z}{\mathcal T(t)}\right).
$$

For unlimited bandwidth $f=1$. Thus $u_c=(1+\epsilon I)^{-4}$ with $I=\beta\int_{t_a}^{t_c}\mathcal T(t)dt\simeq3.82321$. The retained comoving entropy fraction for constant thermal degrees of freedom is $u_c^{3/4}$. The 99% benchmark below applies to comoving **energy**.

| Continuum | $u_c$ at full transmission | Entropy fraction | $\epsilon$ giving $u_c=.99$ |
|---|---:|---:|---:|
| Unlimited bandwidth | .00184781 | .00891235 | .00065802 |
| $\Omega L=291.55$ using $1/\tau$ | .394845 | .498104 | .0131303 |

Restoring $Q$ raises $u_c$ by at most $\int_{t_a}^{t_c}e^{4(N-N_a)}Q\,dt/r_a\simeq1.20\times10^{-9}$. Indeed the heated solution stays above the unheated one by scalar comparison, and the loss term increases with $r$ at fixed cutoff because every Bose occupation increases with temperature. Subtraction then bounds the difference by the integrated heating.

**These fractions diagnose the failure of a fixed background at large transmission.** Near the cut the original radiation supplies more than 99.99% of $H^2+R^{-2}$ through the term $2r$. A large reduction changes the expansion or requires a compensating gravitational contribution. Emission toward the interiors carries momentum and can return. The angular continuum also has tangential stresses. A coupled calculation must solve for the bulk stress and transport, the junction conditions, the wall and the new cut together. Retaining the old outgoing mass history while subtracting the heat from the wall would generally violate the gravitational constraints. The original entropy ruler and fitted length would also need rechecking.

Run `python3 -IB heat.py` with the two linked studies in sibling directories. The code checks phase space by two integrations, repeats the background with LSODA and Radau, solves for $z$ with DOP853 and checks the heated energy equation with Radau. The reported digits describe numerical agreement within the assumed model.
