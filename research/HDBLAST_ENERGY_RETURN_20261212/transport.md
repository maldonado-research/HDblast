# Can binary collisions quickly spread the beam pressure?

**At the first electric zero in each pulse, the fractional rate at which the specified binary collisions can change the charged pressure difference is below $1.36\times10^{-10}$ per unit $s$.** Two-photon annihilation accounts for at most $2.3\times10^{-13}$ of the rate in these units. These are upper bounds on the magnitude of an instantaneous derivative. Even the upper rate would take over $7.35\times10^9$ clock units to change the pressure difference by its starting value if the derivative stayed fixed.

Decelerating charges can scatter faster. The calculation does not integrate the rate through a return of energy to the field. It also leaves open collective deflection, including filamentation, which can grow without binary collisions.

## Distribution and collision model

Use natural units with energy and momentum in $\Omega_0$, density in $\Omega_0^3$, pressure in $\Omega_0^4$, cross section in $\Omega_0^{-2}$ and $ds=\Omega_0\,d\tau$ for proper time $\tau$. Take the two primary [Cloud 8](https://doi.org/10.5281/zenodo.25137494) first zeros after the peak. Set the residual electric field to zero. With $q=.303$, relative radius $\alpha$, mass $\mu$ and potential $A$, each birth row $(A_b,y_b,w)$ supplies both charge signs in equal numbers. At a six-point Gauss–Laguerre node $z$ of weight $g$,

$$
dn=\frac{wg}{q^2\alpha^3},\qquad p_z=\pm\frac{A-A_b}{\alpha},\qquad
p_\perp^2=\frac{y_b z}{\pi\alpha^2},\qquad E=\sqrt{\mu^2+p_z^2+p_\perp^2}.
$$

Use the full set of cohorts. Write $M_j=\int E^j\,dn$ and
$Z=P_L-P_T=\int(p_z^2-p_\perp^2/2)\,dn/E$ for the longitudinal pressure minus the average of the two transverse pressures.

| Pulse | $M_0$ | $M_{-1}$ | $M_{-2}$ | $Z$ |
|---:|---:|---:|---:|---:|
| 0 | $3.95264\times10^{-5}$ | $6.02350\times10^{-8}$ | $9.40743\times10^{-11}$ | .0265340 |
| 1 | $3.94625\times10^{-5}$ | $5.92092\times10^{-8}$ | $9.09747\times10^{-11}$ | .0268887 |

Assume an unpolarized dilute Boltzmann gas of one electron-like species and its antiparticle. Use uncorrelated incoming particles and tree-level vacuum scattering kinematics. For elastic scattering replace a spacelike photon denominator $t$ by $t-\lambda^2$ and likewise for the exchange diagram of identical charges. Use a constant $\lambda\ge10^{-8}$ in these units. This floor is about $1/7400$ of the comparison scale $q\sqrt{M_{-1}}$ at the zeros. It is an explicit assumption. A directional plasma response need not admit any such scalar screening prescription.

Include elastic collisions of both like and unlike charges and annihilation into two photons. Count the stress of surviving charges only. Omit blocking, incoming photons, radiative scattering, spin correlations, repeated soft exchange beyond the screened Born model and external fields during a collision. In particular, slow relative motion can invalidate the Born approximation even when both particles are fast in the shell frame.

## Angular weight for boosted beams

For a pair with shell-frame energies $E_1,E_2$ write $X=E_1 E_2$. In its center of momentum let the incoming direction be $n$, momentum magnitude $k$, energy per particle $E_c=\sqrt{k^2+\mu^2}$, speed $\beta=k/E_c$ and invariant $S=4E_c^2$. The Møller flux factor is $v_M=2\beta E_c^2/X$. Let $c=\cos\theta$ be the scattering cosine in that frame. The transport weight is
$$
W=1-P_2(c)=\tfrac32(1-c^2).
$$
A direct reversal simply exchanges the two momenta, leaving the pressure unchanged. For two equal cold beams along the axis, one elastic collision removes exactly the fraction $W$ of that pair's initial $Z$.

With arbitrary incoming momenta we use the following bound on the change averaged over the outgoing azimuth at fixed $c$,
$$
\left|\langle\Delta Z_{\rm pair}\rangle\right|
\le \frac{20}{3}(E_1+E_2)\frac{k^2}{X}\,W . \tag{1}
$$
The azimuthal average is essential because a deflection linear in $\theta$ need not vanish event by event.

To prove (1), let $b$ be the center-of-momentum velocity in the shell frame, $\gamma$ its Lorentz factor and $T=\operatorname{diag}(-1/2,-1/2,1)$. Use positive square roots $B=(I-bb^T)^{1/2}$, $L=(I-\beta^2bb^T)^{1/2}$. Boosting gives momenta $E_i b\pm kBn$ and $X=\gamma^2 E_c^2|Ln|^2\ge E_c^2$. Thus
$$
Z_{\rm pair}=(E_1+E_2)\left[b^TTb+\frac{k^2}{\gamma^2 E_c^2}f(Ln)\right],
\qquad f(v)=\frac{v^THv}{|v|^2},\qquad H=L^{-1}BTBL^{-1}.
$$
Here $\|H\|\le1$ since $\|BL^{-1}\|\le1$. Put $v=Ln$, $w=Ln'$ for outgoing direction $n'$, and $\delta=f(w)-f(v)$. Then
$$
|v|^2\delta=w^T[H-f(v)I]w+(|v|^2-|w|^2)\delta .
$$
The first term averages to at most $2(1-c^2)$ in absolute value by resolving $n'$ parallel and perpendicular to $n$. The parallel term vanishes and the cross term averages to zero. The difference of two unit-direction projectors has trace norm twice the sine of their angle. Hence $|\delta|\le 2|v-w|/\max(|v|,|w|)$ by projection onto each perpendicular plane. Choose the sign of $n'$ giving $n\cdot n'=|c|$, which leaves its stress unchanged. The second term has magnitude at most $4|v-w|^2\le8(1-c^2)$. Combining proves (1).

## Collision kernels and rate bound

Write $a_{\rm em}=q^2/(4\pi)$, $x=(1-c)/2$, $t=-4k^2x$, $u=-4k^2(1-x)$. For clarity the spin-averaged single-diagram squares used here are
$$
T_t=2q^4\frac{(S-2\mu^2)^2+(u-2\mu^2)^2+4\mu^2t}{(t-\lambda^2)^2},\qquad
T_s=2q^4\frac{(t-2\mu^2)^2+(u-2\mu^2)^2+4\mu^2S}{S^2}.
$$
These are the usual QED current traces with the stated screening change. They follow by contracting the two vector traces using $\operatorname{tr}[(\not p+m)\gamma^\nu(\not r+m')\gamma^\eta]=4[p^\nu r^\eta+p^\eta r^\nu+(mm'-p\cdot r)g^{\nu\eta}]$, with negative mass sign for antiparticle spin sums.

Set $\sigma_2=\int W\,d\sigma$. For each diagram separately use $d\sigma/dx=T_i/(16\pi S)$. The squared sum of two amplitudes is at most twice the sum of their squares. Consequently $\sigma_2\le2(\sigma_{2,t}+\sigma_{2,s})$ for opposite charges. For like charges the exchange contribution has the same angular integral as the direct term by symmetry of $W$. The identical outgoing factor $1/2$ gives $\sigma_2\le2\sigma_{2,t}$.

The numerators after removing $2q^4$ are at most $2(S-2\mu^2)^2$ and $3S^2/2$, respectively. Using $W=6x(1-x)$ and $x(1-x)/(x+d)^2\le1/(x+d)$ with $d=\lambda^2/(4k^2)$ gives
$$
\sigma_{2,t}\le\frac{24\pi a_{\rm em}^2(S-2\mu^2)^2}{S(4k^2)^2}\,\mathcal L,
\qquad \mathcal L=\log(1+4k^2/\lambda^2),\qquad
\sigma_{2,s}\le\frac{3\pi a_{\rm em}^2}{S}.
$$

Here $E_c\le\sqrt X<1330$, so $\mathcal L<53$. Also $\mathcal L\le2k/\lambda$. To keep control even as $k\to0$, use $(1+\beta^2)^2/\beta=4\beta+(1-\beta^2)^2/\beta$. The direct contribution to $v_M k^2\sigma_2/X$ is bounded before the factor of two by
$3\pi a_{\rm em}^2 E_c^2(1+\beta^2)^2\mathcal L/(\beta X^2)$. Applying the two logarithm bounds to the respective terms yields for either charge combination
$$
v_M\frac{k^2}{X}\sigma_2\le\pi a_{\rm em}^2
\left[\frac{24(53)+3}{X}+\frac{12\mu^3}{\lambda X^2}\right].
$$
Multiply (1) by the flux and integrate with $dn_1\,dn_2/2$ to count unordered pairs. The energy factors separate, giving
$$
|Z'_{\rm elastic}|\le \frac{20\pi a_{\rm em}^2}{3}
\left[(24(53)+3)M_0M_{-1}+
\frac{12\mu^3}{\lambda}M_{-1}M_{-2}\right].
$$

For annihilation, the unpolarized tree cross section with the identical-photon factor is
$$
\sigma_{\gamma\gamma}=\frac{\pi a_{\rm em}^2}{S\beta^2}
\left[(3-\beta^4)\log\frac{1+\beta}{1-\beta}-2\beta(2-\beta^2)\right].
$$
It follows, for example, by integrating the squared amplitude $2q^4[r/h+h/r+2\mu^2 U-\mu^4 U^2]$ against $dc/(64\pi S\beta)$ with $r,h=S(1\pm\beta c)/4$ and $U=1/r+1/h$. The product $v_M\sigma_{\gamma\gamma}\le3\pi a_{\rm em}^2\operatorname{atanh}(\beta)/(\beta X)$ remains finite at threshold. The increasing ratio $\operatorname{atanh}(\beta)/\beta$ is below 10 at the largest allowed speed. Removing a pair changes charged stress by at most $E_1+E_2$. Each sign supplies half of each moment, giving
$$
|Z'_{\rm annihilation}|\le15\pi a_{\rm em}^2 M_0M_{-1}.
$$

## Recheck

Run `python -I -B transport.py` with NumPy. [The checker](transport.py) reconstructs the number, energy and pressure difference in the archived normalization. It also checks the following inequalities using rational arithmetic on the stored binary inputs, rounding each weighted contribution outwards at spacing $10^{-30}$ before dividing by $q^2\alpha^3$,
$$
M_0<3.96\times10^{-5},\quad M_{-1}<6.03\times10^{-8},\quad
M_{-2}<9.41\times10^{-11},\quad Z>.0265 .
$$
For inverse moments use $E\ge p=|p_z|$. For $Z$ use $(p^2-p_\perp^2/2)/E\ge p-(\mu^2+2p_\perp^2)/(2p)$. The exact six-node rule has mean $z=1$ and largest node at most 18 by the row sums of its tridiagonal Jacobi matrix. These checks concern the mathematical rule applied to the recorded births. The [stored outputs](transport.json) include the reconstructed moments in the table order. No error bound for the original trajectories is implied.
