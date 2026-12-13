# Can quantum feedback interrupt the climb or the approach to a turn?

On a contracting history, one active curl eigenfield and its local charged quantum states can remain in the calculation for up to seven proper time units. Under the conditions below, the correction to scalar acceleration has magnitude below $4\times10^{-9}$ throughout that interval. Its **signed integral over any subinterval** has magnitude below $1.3\times10^{-15}$. With the additional slope bound after .03, the nine-unit estimate gives $7\times10^{-10}$ and $1.5\times10^{-15}$ respectively. A symmetry lets a unit Hopf mode meet this test in a larger system with any finite number of unseeded orthogonal modes.

These estimates hold on each prefix satisfying the stated conditions. They do not assume the shell reaches a turn. The signed integral bounds the direct wave term in the equation, without accounting for the subsequent evolution of a perturbed scalar state.

## 1. Assumptions and results

Use the [finite local shell model](../HDBLAST_MANY_WAVES_20261213/model.md) with one smooth real curl eigenfield $P(z)$ on the three-sphere, normalized by $\langle |P|^2\rangle=1$, $\sup|P|\le M_*\le10$, curl index $2\le |n|\le12$ of either sign, and $c=n/(a_0\lambda)$. Take the four archived input files separately, linearly interpolated in proper time from contact. Set the incoming amplitude $j$ to zero after the last knot. Thus $|j|<5$, its duration is below $.00614$ and $\int j^2dt<.01313$. Keep the archived charge $q=.303$, the fixed subtractions $0\le Z_E,Z_m\le.04$, initial magnetic coefficient $|x_0|^2\le10^{-35}$, initial electric coefficient $y_0=0$, and $0\le C_0\le I$ with initial excitation $D(0)\le10^{-28}$. The canonical momentum cutoff $K$ is fixed in each run. The local Dirac equation neglects magnetic deflection, spatial transport and collisions.

Allow an additional nonnegative ordinary radiation density $r_f$ with $\dot r_f+4Hr_f=\Gamma u^2$, $\Gamma\ge0$, initially zero. The slope $V_\phi$ and damping can differ from those in the earlier shell study. We assume the same gravitational and balance laws, counting $r_f$ alongside $r_+$ with no additional trace, and
$$
 \dot\phi=u,\qquad \dot u=2b_s j-(b_s^2+\Gamma+3H)u-V_\phi-f,\qquad
 f=\epsilon Bxy/\alpha^4 .
$$
Here $B$ is the archived coupling and $0\le b_s\le151$ is the scalar coupling to the incident wave. Use the same contact geometry and constraint residual $|\Delta|<10^{-17}$. Work up to the stated proper deadline or the first turn, on any prefix from contact on which
$$
 .94\le\alpha\le1,\quad -.03\le H\le0,\quad |u|\le.2,\quad
 0\le V,\quad |V_\phi|\le17,\quad
 E_+=V+u^2/2+r_f+r_+\le.02.
$$
The damping sign is the only feature of $\Gamma$ used for the bounds. The argument requires absolutely continuous states on the prefix.

The nine-unit row additionally requires $|V_\phi|\le.032$ from .03 onward on the prefix in question. This explains why its energy bound is tighter than the seven-unit bound. For each row choose **$M_* R+3\le K\le2.5\times10^{10}$**. The table entries are strict upper bounds. Here $A$ is the conformal electric impulse, $Q_+$ is the positive wave and excitation energy before conversion to shell units, and $\widetilde r,\widetilde{\mathcal T}$ refer only to the waves and charged field. The same bounds apply to $r_+$ and $|\mathcal T_+|$ respectively.

| Proper deadline | $R$ for $\lvert A\rvert$ | $Q_+$ | $\lvert\widetilde r\rvert$ | $\lvert\widetilde{\mathcal T}\rvert$ | $\lvert f\rvert$ | $\lvert\int f\,dt\rvert$ |
|---:|---:|---:|---:|---:|---:|---:|
| .03 | $10^6$ | $1.2\times10^5$ | $3.1\times10^{-20}$ | $6\times10^{-14}$ | $4\times10^{-15}$ | $10^{-20}$ |
| .055 | $2\times10^6$ | $6\times10^5$ | $1.6\times10^{-19}$ | $1.4\times10^{-13}$ | $2\times10^{-14}$ | $4\times10^{-20}$ |
| 4.5 | $2.2\times10^8$ | $1.4\times10^{11}$ | $3.6\times10^{-14}$ | $6.4\times10^{-11}$ | $10^{-9}$ | $5\times10^{-16}$ |
| 6 | $3\times10^8$ | $3.3\times10^{11}$ | $8.5\times10^{-14}$ | $10^{-10}$ | $2\times10^{-9}$ | $8\times10^{-16}$ |
| 7 | $4\times10^8$ | $6.6\times10^{11}$ | $1.7\times10^{-13}$ | $1.5\times10^{-10}$ | $4\times10^{-9}$ | $1.3\times10^{-15}$ |
| 9 | $3\times10^8$ | $2.2\times10^{10}$ | $5.7\times10^{-15}$ | $2.6\times10^{-11}$ | $7\times10^{-10}$ | $1.5\times10^{-15}$ |

## 2. Magnetic impulse and one-sided drive variation

Let primes denote conformal derivatives, $d\eta=\lambda dt/\alpha$. Define
$$
 A'=y,\quad A(0)=0,\quad x=x_0+cA,\quad W=x_0A+cA^2/2,\quad W'=xy,\quad
 g=B\alpha u/\lambda.
$$
Write $S$ for the tabulated energy ceiling, $T$ for the proper deadline, and stop also at a first $Q_+=S$ or $|A|=R$. On this prefix
$$
 \operatorname{range}(W)\le P_*:=2X R+c_* R^2/2,\qquad
 |f|\le\epsilon B(X+c_*R)\sqrt{2S/.96}/.94^4 ,
$$
where $X=3.17\times10^{-18}$, $c_*=5.65\times10^{-9}$. This uses $Q_+=D+(x^2+(1-Z_E)y^2)/2$. For any subinterval $[l,r]$ in proper time, integrate the increasing weight $\alpha^{-3}$ against $dW$. The exact identity is
$$
 \frac{\lambda}{\epsilon B}\int_l^r f\,dt
 = \alpha(l)^{-3}[W(r)-W(l)]+\int_l^r [W(r)-W(t)]\,d(\alpha^{-3}).
$$
Its absolute value is bounded by $P_*/.94^3$. This explains why the signed impulse bound is much smaller than the acceleration bound times elapsed time.

To bound the energy, put $w=\alpha u$ and use
$$
 \dot w=L-d w,\qquad
 L=\alpha(2b_s j-V_\phi-f-2Hu),\qquad d=b_s^2+\Gamma\ge0 .
$$
Since $w(0)=0$, integrating the derivative of $|w|$ gives $\int d|w|\,dt\le\int |L|dt-|w(t)|$, where the integrand on the left is the product $d\,|w|$. Therefore the total variation of $w$ is at most $2\int|L|dt-|w(t)|$. Both the positive and negative variations are at most $\int|L|dt$. Cauchy–Schwarz gives $\int|j|dt<.009$. Thus each one-sided variation of $g$ is below
$$
 \frac B\lambda\left[2(151)(.009)+L_*+T(2(.03)(.2)+\sup|f|)\right]<J
$$
with $J=38,43,913,1206,1402,42$ for the six rows in order. Here $L_*$ bounds $\int|V_\phi|dt$. Use $17T$ for the first five rows and $17(.03)+.032(9-.03)$ for the last. The bound avoids exponential growth over billions of conformal time units. Since $g(0)=0$, the work by the scalar satisfies, for any terminal time on the prefix,
$$
 \int_0^\eta g\,dW=\int_0^\eta [W(\eta)-W(s)]\,dg(s)\le J P_*.
$$
Positive variation costs at most $J[W(\eta)-\min W]$ and negative variation costs at most $J[\max W-W(\eta)]$.

## 3. An upper budget and a lower cost

The gravity equation and prefix assumptions give $|\mathcal T_+|<.00005$ from $.028K\sqrt{\epsilon E_+}/\alpha$ and $|\dot H|<1300$ using $|j-b_su|\le5+151(.2)$. Consequently $\xi H^2<2.2\times10^{-48}$ and $2\xi|\dot H+2H^2|<7\times10^{-42}$. To use the [integrated mass-work proof, Section 2](../HDBLAST_FIRST_PULSE_20261213/masswork.md) at longer times, the mass $m=\mu\alpha$ now exceeds $.268$. In that proof the constants from integrating $\omega^{-3}$ and $\omega^{-5}$ on translated balls are bounded by $.361$ and $.154$ respectively after taking square roots. Also
$$
 \int |m'|d\eta\le\mu(.06),\quad |m'|\le\mu(.03)/\lambda,\quad
 \int |m''|d\eta\le\mu\,9(1300+2(.03)^2)/\lambda .
$$
The diagonal term of the mass work is nonpositive because the shell contracts. Substitution in the commutator bound gives the following strict budget on the stopped interval, with $M$ the raw mass derivative,
$$
 Q_+(\eta)=Q_+(0)+\int_0^\eta g\,dW+\int_0^\eta M\alpha'\,d\eta'
 \le2\times10^{-28}+J P_*+2.8\times10^{-6}\sqrt S+.002S<S .
$$
The density and trace ceilings follow from $r_+=\epsilon Q_+/\alpha^4$, $|\mathcal T_+|\le\epsilon(.028)K\sqrt S/\alpha^3$ and the signed shifts above.

It remains to exclude $|A|=R$. At every position the local impulse always lies on the line spanned by $P(z)$. Orient that line along its terminal value. The terminal magnitude is $L_z=R|P(z)|$, with $\langle L_z^2\rangle=R^2$. For zero profile take zero gain. Use the [matrix scattering bound, Sections 4 and 5](../HDBLAST_PAIR_SOURCE_20261213/cone.md) with no transverse impulse, trimming fraction $\delta=.003$, $\rho=1-2\delta$, transverse disk radius $U=3$, and conformal time ceiling
$$
 T_*=1.5\times10^7,\quad 2.7\times10^7,\quad 2.2\times10^9,\quad 2.9\times10^9,\quad 3.4\times10^9,\quad 4.34\times10^9
$$
respectively. All selected cylinders fit inside the canonical ball. The scattering exponent can use $T_*$ before integrating over transverse momentum. The resulting gain at a site is at least
$$
 \frac{q^2\rho^2 L_z^3}{2\pi^3\mathrm e T_*}
 \exp\left(-\frac{\pi T_*\mu^2}{\rho L_z}\right)
 \left[1-\exp\left(-\frac{\pi T_*U^2}{\rho L_z}\right)\right].
$$
The bracket exceeds $.999$ for $0<L_z\le10R$. For $a_*=\pi T_*\mu^2/\rho$, apply Jensen to the decreasing convex function $x\mapsto e^{-a_*x}/x$ with $x=1/L_z$ under the weight $L_z^2/R^2$. The weighted mean of $1/L_z$ is $\langle L_z\rangle/R^2\le1/R$. Hence the spatially integrated gain exceeds
$$
 G=\frac{.999q^2\rho^2R^3}{2\pi^3\mathrm e T_*}
 \exp\left(-\frac{\pi T_*\mu^2}{\rho R}\right).
$$
The integrated squared endpoint projection error is bounded by $q^2 U^2(\mu^2+U^2)/(4\pi^2\delta)<64$. For a nonvacuum initial covariance the [initial excitation allowance](../HDBLAST_INITIAL_STATE_20261213/logshell.md) is at most $\sqrt{(1+K/.268)D(0)}<4\times10^{-9}$ in the amplitude norm. Thus $\sqrt D>\sqrt G-9>\sqrt S$, contradicting $D\le Q_+<S$. The [rational checks](waves.py) use $e^{-z}\ge(1-z/64)^{64}$ for the exponents here, and verify both strict margins in every row. Neither stopping condition can occur.

## 4. An exact solution in larger wave spaces

Choose a unit Hopf field, for instance $P=\operatorname{Re}(z_1dz_2-z_2dz_1)$ with the [orientation giving curl 2](../HDBLAST_MANY_WAVES_20261213/profiles.md). It has unit norm at every position. An orientation reversal gives the other helicity. Seed only this mode. Take the same rotationally covariant initial spinor preparation at every site, such as the instantaneous negative projector or the mass-only first slope from the shell study.

For a trajectory supported on $P$ the local impulse is $P(z)A(\eta)$. A spatial rotation taking a fixed axis to $P(z)$ conjugates the Dirac Hamiltonian by a spin rotation while rotating canonical momenta. It leaves the mass term invariant. The initial covariance transforms in the same way. The momentum ball and measure are rotation invariant, so the evolved current transforms as a vector. Rotations fixing the local axis force the current to be parallel to it. Its coefficient is independent of position because all local impulse histories are related by such rotations.

The resulting current is exactly $j_{\rm loc}(\eta)P(z)$. Its projection on every additional orthogonal wave vanishes. All their magnetic and electric coefficients remain zero, since the scalar drive is diagonal in the curl basis. This constructs a solution of the enlarged system, and uniqueness preserves it under the same regularity assumptions. The argument gives an invariant family in any finite such enlargement. It does not show that the family is stable under a perturbation of the other seeds, or that generic simultaneously active modes satisfy this long-time estimate.
