# Do the shell estimates survive finite logarithmic subtractions?

**Yes, for the prescription below.** The bounds on the scalar motion and the excluded impulses in [the two-wave proof](../HDBLAST_PAIR_SOURCE_20261213/cone.md) and [the separate impulse tests](../HDBLAST_PAIR_SOURCE_20261213/rectangular.md) survive. Their upper density bounds also hold for the absolute value of the modified shell density. The logarithmic subtraction makes the instantaneous-vacuum initial density negative. We keep this term in the gravitational equations.

Use both archived launches at both resolutions, the same two positive curl modes and either spatial profile. Allow any initial local mode covariances $0\le C_0\le I_4$ whose total instantaneous excitation energy is $D(0)\le10^{-28}$. This includes the instantaneous filled negative subspace at contact. Keep the same finite canonical ball, spatial averages, unitary evolution and neglect of transport and magnetic forces as in [cone.md](../HDBLAST_PAIR_SOURCE_20261213/cone.md). With $c=K/K_0$ and $K\le2.5\times10^{10}$, the following bounds hold from contact through $t=.002$.

| Placement | Minimum radius $K_0$ | Upper limit on $\lvert\widetilde r\rvert$ |
|---|---:|---:|
| Either | $10^8$ | $8.3\times10^{-19}c^2$ |
| Disjoint maxima | $4\times10^6$ | $1.33\times10^{-21}c^2$ |
| Either, using the angular test | $1.5\times10^{10}$ | $2.37\times10^{-14}$ |

Where applicable take the smallest limit. The scalar satisfies $u>.118$ for $300000\le s\le .002\lambda$ and $.000209<\phi(.002)<.000272$. These conclusions cover both the logarithmic prescription and the original instantaneous energy subtraction alone. Either can use the archived contact gap mass or impose the exact initial constraint.

## Keeping the work identity

Write $N$ for the instantaneous negative projector and $H_D$ for the Dirac Hamiltonian. For an arbitrary covariance use $D=\langle\int w\,d\nu\rangle$ with $w=\operatorname{tr}H_D(C-N)$. As in [the endpoint comparison](../HDBLAST_PAIR_SOURCE_20261213/windows.md), $w\ge\omega\|C-N\|_{\rm HS}^2$ with equality for projectors. Thus the Hilbert–Schmidt mass estimate in [cone.md](../HDBLAST_PAIR_SOURCE_20261213/cone.md) still applies. Unitary evolution gives $dw=\operatorname{tr}[(dH_D)(C-N)]$ and the same work identity, with $C-N$ in the current and mass derivative.

Primes are conformal derivatives, dots proper-time derivatives, $\alpha=a/a_0$, $H=\dot a/a$ and $m=\mu\alpha$. The radius $K$ is dimensionless in the original momentum units and fixed in time. Adopt
$$
 Z=\frac{q^2}{6\pi^2}\log K,\qquad
 \widetilde D=D-\frac Z2\left(|y|^2+\tfrac32(m')^2\right),\quad
 \widetilde{\mathcal J}=\mathcal J-Z y',\quad
 \widetilde M=M-\tfrac32 Z\mu m'' .
$$
Here $D$, $\mathcal J$ and $M$ are the original instantaneous excitation energy, projected current and mass derivative. The electric term is already projected onto the orthonormal wave profiles. There is no constant offset or reset. The choices obey $\widetilde D'=y\cdot\widetilde{\mathcal J}+\alpha'\widetilde M$. Use $\widetilde{\mathcal J}$ in the wave equations. Equivalently,
$$
 x_n'=c_n y_n,\qquad (1-Z)y_n'=(g-c_n)x_n-\mathcal J_n.
$$
The [checker](logshell.py) gives $.023<Z<.04$. Total wave plus matter energy $\widetilde Q=(|x|^2+|y|^2)/2+\widetilde D$ can be signed. Introduce the auxiliary quantity
$$
 Q_+=\widetilde Q+\tfrac34 Z(m')^2
 = D+\tfrac12\big(|x|^2+(1-Z)|y|^2\big)\ge D\ge0.
$$
Direct differentiation gives
$$
 Q_+'=g\,x\cdot y+M\alpha',\qquad
 |x\cdot y|\le Q_+/\sqrt{1-Z},\qquad
 |M|\le(.028)K\sqrt D .
$$
The last inequality is the ball estimate of [cone.md](../HDBLAST_PAIR_SOURCE_20261213/cone.md). In particular the original excitation cost at a trial impulse is still bounded above by $Q_+$. The unmodified sum $D+(|x|^2+|y|^2)/2$ along this new solution is at most $Q_+/(1-Z)<1.042 Q_+$ when $Q_+>0$.

## The signed terms in gravity

In the [shell equations](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) use $\widetilde r=\epsilon\widetilde Q/\alpha^4$ and $\widetilde{\mathcal T}=\epsilon\widetilde M/\alpha^3$. Define $r_+=\epsilon Q_+/\alpha^4$, $\mathcal T_+=\epsilon M/\alpha^3$ and $\xi=3\epsilon Z\mu^2/(4\lambda^2)$, with $10^{-45}<\xi<2.4\times10^{-45}$. Since $m'=\mu\alpha^2 H/\lambda$ and $m''=\mu\alpha^3(\dot H+2H^2)/\lambda^2$,
$$
 \widetilde r=r_+-\xi H^2,\quad
 \widetilde{\mathcal T}=\mathcal T_+-2\xi(\dot H+2H^2),\quad
 4\widetilde r-\widetilde{\mathcal T}=4r_+-\mathcal T_++2\xi\dot H .
$$
Write $E_+=V(\phi)+u^2/2+r_+$ and $\widetilde E=E_+-\xi H^2$. With $F=j_{\rm in}^2$ and $P_r=(j_{\rm in}-b_s u)^2$ the scalar and wave equations give
$$
 \dot E_+=F-P_r-H(3u^2+4r_+-\mathcal T_+).
$$
Subtracting $2\xi H\dot H$ gives the corresponding equation for $\widetilde E$ with both signed terms. The gap mass equation uses $\widetilde E$. Differentiation with that equation gives $\dot\Delta=0$ for
$$
 \Delta=H^2+a^{-2}-\widetilde E(2+\widetilde E)-m_g/a^4 .
$$
Initially $0\le r_+(0)<5\times10^{-53}$ and $|\widetilde r(0)|<5\times10^{-53}$. For the instantaneous vacuum specifically, $r_+(0)<2\times10^{-60}$ and the logarithmic prescription gives $-5.1\times10^{-54}<\widetilde r(0)<-2\times10^{-54}$. The archived contact mass gives $|\Delta|<10^{-17}$, including this change. Imposing the exact constraint at contact instead gives $\Delta=0$. At the same initial radius, $H$ and quantum state, the two exact constraint masses with and without subtraction differ by less than $10^{-50}$. This comparison concerns the mass shift alone, separate from rounding of the archived contact state.

Eliminating $m_g$ gives an explicit first-order equation for $H$,
$$
 [1+2\xi(1+\widetilde E)]\dot H=
 -a^{-2}-2H^2+2\widetilde E(2+\widetilde E)+2\Delta
 -(1+\widetilde E)(3u^2+4r_+-\mathcal T_+)-F-P_r .
$$
Thus the $m''$ term introduces no independent initial datum. For the original model put $Z=\xi=0$ throughout. In that case the initial density is $r_+(0)$, all bounds on the magnitudes of corrections remain valid and the coefficient of $\dot H$ is one.

## Closing the bounds

Until a first exit take $-.03<H<0$, $|u|<.168$, $|\phi|<.0004$ and $r_+<2\times10^{-13}$. These imply $.9999<\alpha\le1$, $4.69<a<4.71$, $\eta<906000$, $\xi H^2<\sigma=2.2\times10^{-48}$ and $|\mathcal T_+|<2\times10^{-10}$ by the ball mass bound. Since $V\ge0$ here, $0\le3u^2+4r_+\le6E_+$. The same incident flux integral and energy estimate as [Section 4 of the shell proof](../HDBLAST_PAIR_SOURCE_20261213/scattering.md) now give
$$
 0\le E_+ +\int_0^t P_r\,dt
 \le \frac{5\times10^{-53}+.01313+.03(.002)(2\times10^{-10})}{1-.18(.002)}<.0132.
$$
In particular the scalar boxes are strict, $|g|<1.87$, $-\sigma<\widetilde E<.0132$, and the coefficient of $\dot H$ is at least one. Write $E_b=.0132$, $d=10^{-17}$ and $\tau=2\times10^{-10}$. An upper bound for $\dot H$ is
$$
 \max(0,-1/4.71^2+2E_b(2+E_b)+2d+(1+E_b)\tau)<.009 .
$$
A lower bound is $-L-F-P_r$, where
$$
 L=1/4.69^2+2(.03)^2+4\sigma+2d+(1+E_b)(6E_b+\tau) .
$$
Integrate with $\int(F+P_r)dt<.0264$ to obtain $-.03<H<0$ strictly. For a pointwise check, all incident knots satisfy $|j_{\rm in}|<5$, hence $F<25$. With $b_s\le95(.01)^{-.1}<151$, we have $P_r<(5+151(.168))^2$ and $|\dot H|<1000$. Thus
$$
 |m'|<1.9\times10^{-11},\quad |m''|<1.4\times10^{-15},\quad
 |\widetilde M-M|<2.5\times10^{-17},\quad
 |\widetilde{\mathcal T}-\mathcal T_+|<5\times10^{-42}.
$$

The scalar acceleration error is bounded by $3|Hu|+B r_+/.97<.02$ since $\sqrt{1-Z}>.97$. Also $|Hu|<.006$. These are exactly the allowances needed by the [knot enclosure](../HDBLAST_PAIR_SOURCE_20261213/previous/excursion.py). Its scalar bounds and the variations $V_-g<.102$, $V_+g<1.98$ follow on the required intervals as in [scattering.md](../HDBLAST_PAIR_SOURCE_20261213/scattering.md).

## Allowing the initial excitation in the impulse tests

At a proposed first hit compare the actual solution with the instantaneous vacuum evolved on the **same history** by propagator $U$. Denote the comparison energy by $D_{\rm vac}(T)$. In the Hilbert–Schmidt norm weighted by $\omega_T\,d\nu$ and spatial average, the two outgoing covariances differ by at most
$$
 \left\|U(C_0-N_0)U^\dagger\right\|_{\omega_T}
 \le \sqrt{(1+K/.28)D(0)} < \delta_0=4\times10^{-9}.
$$
Indeed the final local impulse has magnitude below $K$ by the same profile maxima used to fit the test cylinders. The mass decreases and $\omega_0>.28$, so $\omega_T/\omega_0\le1+K/.28$. The comparison covariance is a projector. Subtracting the final negative projector from both states and using the reverse triangle inequality gives
$$
 \sqrt{D(T)}\ge\sqrt{D_{\rm vac}(T)}-\delta_0 .
$$
This comparison includes modes outside the selected angular region. It requires no bound on their phases.

Initially $Q_+(0)\le2\times10^{-28}$. The work primitive $W$ still satisfies $W'=x\cdot y$. The same integration by parts and mass allowance therefore give
$$
 \max Q_+\le2\times10^{-28}
 +1.98(\max W-\min W)+10^{-4}(.028)K\sqrt{\max Q_+}.
$$
The extrema are over the elapsed interval. For the first two rows use the scaling in [rectangular.md](../HDBLAST_PAIR_SOURCE_20261213/rectangular.md) and set $b=c$. For the last row use [cone.md](../HDBLAST_PAIR_SOURCE_20261213/cone.md) and set $b=1$. Neither prescribed-history scattering cost depends on the equation for $y'$. The comparison costs exceed $b^2$ times $4{,}530{,}000$, $8{,}350$ and $134\times10^9$, respectively. The checker uses the enlarged seed above and verifies that the budgets are below $b^2$ times $4{,}130{,}000$, $6{,}600$ and $118\times10^9$. In each row subtracting $\delta_0$ from the square root of the base cost leaves it above the square root of the base budget. Scaling by $b\ge1$ preserves the contradiction to $D\le Q_+$. This excludes each first hit and keeps $r_+$ below the bootstrap cap. Since $|\widetilde r|\le\max(r_+,\sigma)$ the tabulated ceilings follow.

For a fixed prescribed history and a positive observation time under the hypotheses of [the large-momentum calculation](uv.md), this subtraction removes the terminal logarithm. The instantaneous initial state retains a contribution $q^2(m'_0)^2\log K/(8\pi^2)$ since $y(0)=0$. The coupled finite estimates do not establish a unique finite part or a regulator-independent current or stress tensor. To reproduce the comparisons run the checks for the underlying shell and impulse estimates and then `python -I -B logshell.py` with the archived inputs present.
