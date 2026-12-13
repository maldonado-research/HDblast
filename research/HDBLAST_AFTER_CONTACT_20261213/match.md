# Can the oscillation preparation start the nonlinear shell?

**Yes at contact.** Both waves can be prepared together using their separate [low frequencies](modes.md), even when the mass is already changing and the gravitational equations are imposed. For each radius $K\ge10^6$ the initial equations have a unique solution in the box below. In the stated model units its distance from the limiting pair of accelerations is less than $5\times10^{-29}/K^2$. This comparison concerns the initial values. The unforced oscillation formula does not solve the subsequent nonlinear equations.

## The modified graph

Use the [previous contact conventions](../HDBLAST_INITIAL_STATE_20261213/contact.md), both profiles, either archived or exact constraint mass and the logarithmic prescription with reference momentum one. At contact write $d=y'(0)$, $h=\dot H(0)$, $v=(0,m'_0)$, $m'_0=\mu H_0/\lambda$, $\omega=\sqrt{r^2+\mu^2}$ and $R=10^6$. Use the closed box
$$
 |d|\le 3\times10^{-26},\qquad |h|\le1 .
$$
Let $\Phi=\operatorname{diag}(\varphi_{n,K}(r))$ for the modes $n=3,12$ and $P,N$ the positive and negative projectors. Define the occupied two-dimensional graph over $N$ by
$$
 J=J_1+J_2=\frac{P\Gamma(v)N}{4i\omega^2}
       +\frac{P\Gamma(w)N}{8\omega^3},\qquad
 w=\left(P_{\rm wave}\Phi d,\;\mathbf 1_{r\ge R}
 \left[\frac{\mu(h+2H_0^2)}{\lambda^2}
       -\frac{3\mu(m'_0)^2}{\omega^2}\right]\right).
$$
Only the electric part changes from the earlier preparation. Since $\|P_{\rm wave}\|\le\sqrt{13}$ and $\|\Phi\|\le1+2\times10^{-16}$, throughout the box
$$
 |v|<2.92\times10^{-14},\quad |w|\le U=1.5\times10^{-18},\qquad
 \|J\|\le b=j/\omega^2,\quad j=7.5\times10^{-15}.
$$
Thus $D(0)\le4\kappa j^2\operatorname{asinh}(K/.28)<3\times10^{-29}$ for $K\le2.5\times10^{10}$ by summing the two positive projections. This suffices for the [finite nonlinear evolution bounds](../HDBLAST_INITIAL_STATE_20261213/logshell.md) over their stated ranges.

## A contraction at contact

Use the [direct contact map](../HDBLAST_INITIAL_STATE_20261213/contactlimit.md), with all subtractions evaluated on the trial pair. In particular, $d_{\rm out}=-\operatorname{diag}(c_n)x_0-\widetilde{\mathcal J}$. No division by $1-Z$ is required. Put $C=N+J+J^\dagger+\mathcal R$ for the occupied projector. The earlier graph calculation gives $\|\delta\mathcal R\|\le8b\|\delta J\|$ and an energy difference at most $8\omega b\|\delta J\|$ per momentum. For fixed $K$, the spatial RMS of $|\delta w|$ is bounded by $\|\Phi\|s$, where $s$ is the Euclidean distance between trial pairs. The nonlinear remainder in the four projected responses and the excitation energy therefore have Lipschitz bounds
$$
 4\kappa j\|\Phi\|\int_0^\infty r^2\,dr/\omega^5<7\times10^{-16},
 \qquad
 \kappa j\|\Phi\|\int_0^\infty r^2\,dr/\omega^4<2\times10^{-16}
$$
respectively. The integrals are $1/(3\mu^2)$ and $\pi/(4\mu)$. We used the trace against any unit Clifford direction, for which the cost is at most four times the matrix norm. Spatial projection is a contraction.

Angular averaging the linear graph terms gives no mixing between the mass and electric components. The spatial response at $d=0$ vanishes exactly by isotropy. Thus
$$
 \widetilde{\mathcal J}
 =\operatorname{diag}(\chi_{n,K})d+\mathcal N,\qquad
 |\mathcal N|\le7\times10^{-16}|d| .
$$
Indeed $J_1$ has imaginary coefficient, while $J_2$ gives the radial multiplier $W\Phi$ from the Clifford trace and $\langle P_{\rm wave}^\top P_{\rm wave}\rangle=I$. Subtracting $Zd$ leaves precisely the [susceptibilities](modes.md), between .0016 and .0019. The linear mass part costs at most $.036\mu/\lambda^2$ per unit change in $h$ by the previous tail estimate. In total the Lipschitz constant for the responses is at most $.0019+.036\mu/\lambda^2+7\times10^{-16}$.

At $d=0$ the previous subtracted energy and mass bounds apply. Adding the changes from $d$ gives $|\widetilde D|<2\times10^{-29}$ and $|\widetilde M|<2\times10^{-13}$. With $E=\epsilon(|x_0|^2/2+\widetilde D)$ and $\mathcal T=\epsilon\widetilde M$ this retains $|E|<10^{-53}$, $|\mathcal T|<10^{-37}$ and the contact residual $|\Delta|<10^{-17}$. Thus the same gravity map
$$
 h_{\rm out}=-a_0^{-2}-2H_0^2-2E^2+2\Delta+(1+E)\mathcal T
$$
has magnitude below one and variation at most $7|\delta E|+2|\delta\mathcal T|\le10^{-27}s$. The wave output has norm below $1.8\times10^{-26}$ since $|x_0|\le3.17\times10^{-18}$. This proves contraction with constant below .002. At the fixed point
$$
 |d-d_{\rm lin}|\le10^{-15}|d_{\rm lin}|,\qquad
 d_{{\rm lin},n}=-\nu_{n,K}^2 x_{0,n}/c_n ,
$$
by moving the linear susceptibility to the left and bounding $\mathcal N$. The agreement uses the exceptionally small initial seed and says nothing about later driving.

## Rate of approach to the limit

For a common trial pair, multiply each cutoff difference below by $K^2$. The low-frequency bounds give
$$
 K^2|\chi_{n,K}-\chi_{n,\infty}|<.0011,\qquad
 K^2\|\Phi_K-\Phi_\infty\|<10^{-18}.
$$
Use $1+\chi=c_n^2/\nu_{n,K}^2$ for the first and differentiate $\Omega^2/(\Omega^2-u)$ for the second. On the retained ball the scaled change of $w$ is below $2\times10^{-43}$. Its contribution to the nonlinear responses and energy is below $2\times10^{-58}$ each by the two integral bounds.

* **Electric.** Above $K$ compare the nonlinear graph remainder with that at $d=0$. The scaled tail is at most $2\kappa j\|\Phi\|\,|d|$ since $\int_K^\infty r^2\,dr/\omega^5\le1/(2K^2)$. Including the susceptibility change gives a scaled electric difference below $4\times10^{-29}$.
* **Mass.** For $J_1$ alone both squared singular values equal $a_1=|v|^2 r^2/(16\omega^6)$. The exact fourth trace is $4\mu a_1/[\omega(1+a_1)]$ by the two diagonal blocks. Adding $J_2$ changes the nonlinear remainder trace by at most $4jU/\omega^5$. The linear mass trace after local subtraction and radial weighting is bounded by $U/r^3$ before multiplying by $\kappa$, using the previous angular estimate $(5\mu^2 U/4+3\mu|v|^2/2)/r^3$. The resulting scaled tail is at most $\kappa(U+4\mu j^2+4jU)/2$. The total scaled mass difference is below $4\times10^{-21}$.
* **Energy.** Replacing the exact projector energy by $2\omega\operatorname{tr}(J^\dagger J)$ costs at most $4j^4/\omega^7$. The cross term vanishes since $\operatorname{tr}(J_1^\dagger J_2)$ is imaginary. The pure $J_1$ term has the previous subtracted primitive, and the pure $J_2$ term is at most $U^2/(16\omega^5)$. Together the scaled tail is bounded by $\kappa(5\mu^2|v|^2/16+U^2/32+j^4/K^2)$. The total scaled energy difference is below $2\times10^{-31}$.

The limiting map therefore exists and inherits the contraction. Applying the displayed gravity variation bound and dividing the combined map error by $1-.002$ proves the fixed point estimate. The [arithmetic checks](match.py) use rational margins. They supplement the linked frequency and shell checks.
