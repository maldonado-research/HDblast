# What survives an arbitrary finite change of the wave basis?

**The shell keeps contracting through proper time .002 for either incident signal at either archived resolution.** At that time $H<-.01303$ and the radius has fallen by more than 18.5 parts per million since contact. The conclusion allows any finite set of orthonormal curl eigenfields, including both helicities. No assumed small upper limit on the wave or charged energy during evolution is needed.

A second conclusion concerns the combination $X=\widetilde E-H$ of total shell density and expansion rate in the fixed dimensionless units below. Its evolution eliminates the unknown reflected flux. We obtain **at least two changes in the relative ordering of the two input signals** that hold across all the allowed wave bases. We can distinguish these two inputs within the model. A four-dimensional source supplying the same boundary data would give the same test.

## 1. System, clocks and initial states

Use the [receiving shell](https://github.com/maldonado-research/HDblast/blob/00136e4b337048777cc1533c2424f543475463ed/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) with the [local Dirac dynamics](../HDBLAST_PAIR_SOURCE_20261213/cone.md) and [finite subtractions](../HDBLAST_INITIAL_STATE_20261213/logshell.md). The four [input files](../HDBLAST_PAIR_SOURCE_20261213/previous/inputs.zip) specify two incident amplitudes at two resolutions, interpolated linearly in proper time $t$ from contact. Take $s=\lambda t$ and $d\eta=ds/\alpha$ with $\alpha=a/a_0$. The final proper time is $T=.002$. Dots denote $t$ derivatives and primes denote $\eta$ derivatives. In particular $H=\dot a/a$, $u=\dot\phi$, $g=B\alpha u/\lambda$, $m=\mu\alpha$. The fixed dimensionless units and charge $q=.303$ are those of the linked shell study. No time in this note is in seconds.

Let $\mathcal P$ have finitely many smooth real wave columns on the unit three-sphere, with normalized spatial average $\langle\mathcal P^\top\mathcal P\rangle=I$. Put $c_i=n_i/(a_0\lambda)$ for their signed curl eigenvalues $n_i$. The energy calculation also allows a zero curl coefficient with zero initial magnetic component. Write $x,y$ for magnetic and electric coefficients, $A'=y$, $A(0)=0$, and $Y=\mathcal P y$. At each position and fixed canonical momentum $|p|\le K$ use
$$
 H_D=\Gamma(p+\mathcal P A,m),\quad iC'=[H_D,C],\quad
 \omega=\sqrt{|p+\mathcal P A|^2+m^2},\quad N=(I-H_D/\omega)/2.
$$
The four Hermitian Clifford matrices satisfy $\{\Gamma_i,\Gamma_j\}=2\delta_{ij}I$. Define $D,M,\mathcal J$ by integrating the traces of $(C-N)$ against $H_D,\mu\Gamma_4$ and the three spatial matrices respectively, with measure $q^2d^3p/(2\pi)^3$. Spatially average the first two and project the third by $\mathcal P^\top$ before averaging. This is a local model without spatial transport of charges, magnetic deflection or collisions. The finite ball and the local dynamics do not describe the exact Dirac spectrum on the sphere.

Take $0<K\le2.5\times10^{10}$ fixed in each run and fixed $0\le Z_E,Z_m\le.04$ as in the [two static subtractions](../HDBLAST_AFTER_CONTACT_20261213/calibration.md). This includes zero subtraction and the original logarithmic choice on their applicable ranges. Use
$$
 x'=cy,\quad (1-Z_E)y'=(g-c)x-\mathcal J,\qquad
 Q_+=D+\tfrac12(|x|^2+(1-Z_E)|y|^2).
$$
The scalar work term in $\dot u$ is $-\epsilon B x\cdot y/\alpha^4$. By orthonormality $\langle |Y|^2\rangle=|y|^2$. Unitarity and the [work identity](../HDBLAST_INITIAL_STATE_20261213/logshell.md) give
$$
 Q_+'=g x\cdot y+M\alpha',\qquad D\ge0,\qquad
 |M|\le(\mu q/\pi)K\sqrt D<.028K\sqrt D\quad (D>0),
$$
and $M=0$ for $D=0$. In particular neither the number of modes nor a pointwise bound on their amplitudes occurs here. The mass inequality uses the translated ball estimate and $\operatorname{tr}H_D(C-N)\ge\omega\|C-N\|_{\rm HS}^2$ for $0\le C\le I$.

Use $|x(0)|^2\le10^{-35}$, $y(0)=0$, $0\le C(0)\le I$, $D(0)\le10^{-28}$. The last condition includes the [first slope preparation](../HDBLAST_INITIAL_STATE_20261213/contact.md) with both spin states occupied on the graph over $N_0$ of
$$
 J_1=(I-N_0)\Gamma_4 N_0\,m'(0)/(4i\omega_0^2).
$$
Indeed $|m'(0)|=\mu|H(0)|/\lambda<2.92\times10^{-14}$. The sum of the positive projections squared is at most $2\|J_1\|_{\rm op}^2$, giving
$$
 D(0)\le\frac{q^2 |m'(0)|^2}{8\pi^2}\operatorname{asinh}(K/.28)<3\times10^{-29}.
$$
The spatial current at contact vanishes for this preparation by momentum reflection. It uses no acceleration datum. We allow the archived gap mass or the exact constraint at contact.

## 2. Contraction without a small wave bound

With $\xi=3\epsilon Z_m\mu^2/(4\lambda^2)$ set
$$
 r_+=\epsilon Q_+/\alpha^4,\qquad \mathcal T_+=\epsilon M/\alpha^3,\qquad
 \widetilde r=r_+-\xi H^2,\qquad
 \widetilde{\mathcal T}=\mathcal T_+-2\xi(\dot H+2H^2).
$$
Use $E_+=V+u^2/2+r_+$, $e=\widetilde E=E_+-\xi H^2$, $V=.01272v^2(3-2v)$ and $v=\phi/.0012$. Let $F=j_{\rm in}^2$, $P_r=(j_{\rm in}-b_s u)^2$ with $b_s$ as in the receiving shell. The same cancellation between scalar input and wave work as in [the signed shell calculation](../HDBLAST_INITIAL_STATE_20261213/logshell.md) gives
$$
 \dot E_+=F-P_r-H(3u^2+4r_+-\mathcal T_+),\qquad
 \Delta=H^2+a^{-2}-e(2+e)-m_g/a^4,\qquad \dot\Delta=0.
$$
Here $m_g$ denotes gap mass. The input data and initial bounds give $|\Delta|<10^{-17}$ and $0\le E_+(0)<5\times10^{-53}$. Eliminating $m_g$ gives
$$
 [1+2\xi(1+e)]\dot H=
 -a^{-2}-2H^2+2e(2+e)+2\Delta
 -(1+e)(3u^2+4r_+-\mathcal T_+)-F-P_r.
$$

Work up to a possible first exit from $-.03<H<0$, $|\phi|<.0004$, $|u|<.168$ and $E_+<.0132$. Then $.9999<\alpha\le1$, $4.699<a<4.7$, $\eta<906000$, $0\le\xi H^2<2.2\times10^{-48}$ and $V\ge0$. In particular $r_+\le E_+$, which gives the dimension-independent estimate
$$
 |\mathcal T_+|\le.028K\sqrt{\epsilon E_+}/\alpha<4\times10^{-5}.
$$
The [checker](model.py) integrates the piecewise linear inputs exactly as binary rationals and finds $\int_0^T Fdt<.01313$. Since $0\le3u^2+4r_+\le6E_+$, integrating $\dot E_+$ and taking the running maximum gives
$$
 \max_{0\le t\le T'}\left(E_+(t)+\int_0^tP_r\,dt'\right)
 \le\frac{5\times10^{-53}+.01313+.03T(4\times10^{-5})}{1-.18T}<.0132
$$
on every provisional interval $[0,T']$. This makes the scalar and energy boxes strict and implies $|g|<1.87$. The $\dot H$ equation gives
$$
 -.14-F-P_r<\dot H<.009-.99999F .
$$
For the upper bound use $1\le1+2\xi(1+e)<1/.99999$ and keep the negative incident term. For the lower bound use $3u^2+4r_+\le6E_+$ and the same trace estimate. Integrating, with $-.00004532<H(0)<-.00004531$ and $\int(F+P_r)dt<.0264$, keeps $H$ strictly inside its box. This proves the estimates through $T$. The projected finite equations are locally Lipschitz on bounded sets with $a,m$ away from zero, using bounded covariances on the finite spatial and momentum domain. The bounds control $x,y,H,\phi,u$ and $A$ on finite intervals, unitarity controls $C$, and the constraint controls $m_g$. Thus no finite-time loss of this domain precedes $T$.

The input integrals obey $\int_0^T Fdt>.0130065$ and $\int_0^T(T-t)Fdt>1.8526\times10^{-5}$. Integrating the upper bound on $\dot H$ once and twice gives
$$
 H(T)<-.01303,\qquad
 \alpha(T)<1-1.85\times10^{-5}.
$$
The second inequality uses $\log\alpha=\int Hdt$ and $e^{-x}\le 1/(1+x)$ for $x>0$. Also $|j_{\rm in}|<5$ and $b_s<151$, so $|\dot H|<1000$ and $|\widetilde{\mathcal T}|<4.1\times10^{-5}$.

## 3. A shell quantity that distinguishes the inputs

In dimensionless shell units define $X=e-H$. The signed equations are
$$
 \dot e=F-P_r-HR,\quad
 \dot H=-a^{-2}-2H^2+2e(2+e)+2\Delta-(1+e)R-F-P_r,
 \qquad R=4e+u^2-4V-\widetilde{\mathcal T}.
$$
Subtracting the equations cancels $P_r$. Completing the square gives
$$
 \boxed{\dot X=2F+a^{-2}+2X^2-2\Delta
 +(1+X)(u^2-4V-\widetilde{\mathcal T}) .}
$$
Reflected power and unknown wave energy have disappeared as separate terms. They can still affect the solution. This identity uses the specific shell law and density normalization. It would be dimensionally incorrect to subtract an unscaled physical energy density and a physical expansion rate.

On every prefix $0<X<C=.0132+.03$ by Section 2. Since $|\phi|\le.168T$, $|v|\le.28$ and $0\le V\le v_*\phi^2$ with $v_*=.01272(3.56)/.0012^2$. Thus $4V<.015$ and
$$
 0<\dot X-2F<.08 .
$$
For a sharper integral comparison, $\phi(0)=0$ implies $\phi(t)^2\le t\int_0^t u^2dt'$. Consequently, on every prefix,
$$
 4\int Vdt\le2v_*T^2\int u^2dt<.26\int u^2dt
$$
when the velocity integral is nonzero. As $(1+C).26<1$, the contribution of $(1+X)(u^2-4V)$ to the integrated equation is nonnegative, including the zero case.

Set $J(t)=\int_0^t F(z)dz$, $L(t)=\int_0^t(t-z)F(z)dz$. For a full or truncated linear segment $[l,h]$ with endpoint amplitudes $p,r$ and length $d$, its contribution to $J$ is $j=d(p^2+pr+r^2)/3$ and that to $L$ is $(t-h)j+d^2(3p^2+2pr+r^2)/12$. Integrating the inequality on $\dot E_+$ from Section 2 twice gives
$$
 \int_0^t E_+(z)dz \le I(t)
 =\frac{5\times10^{-53}t+L(t)+.03(4\times10^{-5})t^2/2}{1-.18t}.
$$
In particular $I(T)<1.859\times10^{-5}$. Put $\tau_*=4.1\times10^{-5}$, $d_*=10^{-17}$, $x_-=.00004531-5\times10^{-53}$ and $x_+=.00004532+5\times10^{-53}$. Then
$$
 \begin{aligned}
 X(t)&>x_-+2J(t)+t[4.7^{-2}-2d_*-(1+C)\tau_*],\\
 X(t)&<x_++2J(t)+t[4.699^{-2}+2C^2+2d_*]+(1+C)(2I(t)+t\tau_*).
 \end{aligned}
$$
The upper bound at $T$ gives $X(T)<.0263$. By monotonicity we may now take $C=.0263$ everywhere in these inequalities. The table gives strict enclosures in all four archived files, allowing the basis, cutoff and other receiver choices to vary independently in the two columns.

| Clock | Signal 0, $X$ | Signal 1, $X$ |
|---|---:|---:|
| $99000\le s\le101000$ | (.00167790, .00175390) | (.00259700, .00268200) |
| $s=204000$ | (.00936790, .00936990) | (.00937780, .00938020) |
| $s=205000$ | (.00946860, .00947070) | (.00946420, .00946650) |
| $s=700000$ | (.02598470, .02601320) | (.02595080, .02597920) |
| $s=800000$ | (.02605800, .02609270) | (.02609390, .02612850) |
| $t=.002$ | (.02614880, .02619010) | (.02620820, .02624950) |

* At nominal $s=100000$, an error of up to 1000 in $s$ and absolute error up to .0004 in $X$ still allow a threshold of .00217 to classify signal 1 above and signal 0 below. At exact $t=.002$ the threshold .02619915 allows an absolute error of .000009. These are hypothetical error tolerances in this model.
* The two $X$ curves cross exactly once **within** $204000<s<205000$. Throughout that interval the linear inputs satisfy $j_0>4.7$, $|j_1|<4.46$. Hence $\dot X_0-\dot X_1>2(4.7^2-4.46^2)-.08>4$. The ordering also reverses at least once within $700000<s<800000$ by continuity. Other crossings outside the first interval are not excluded.

The test distinguishes these prescribed histories. Their physical origin remains open. It requires access to the model's total density, expansion rate and clock. We have no observation of that combination and no statistical estimate of its uncertainty. The four inputs constitute separate data, with no bound here on the continuum limit of the emitter.

## 4. Transferring estimates to a wave calculation

**The mass-work bound holds for the entire interval.** Let $S$ be the maximum of $Q_+$ on any prefix. Section 2 supplies $|m'|<1.9\times10^{-11}$, $\int|m'|d\eta\le\mu(.03)T$, and
$$
 \int |m''|d\eta\le\frac{\mu}{\lambda}\left(.0264+.142T\right)
$$
by integrating $m''=\mu\alpha^3(\dot H+2H^2)/\lambda^2$ using $|\dot H|\le.14+F+P_r$. The [integrated mass proof, Section 2](../HDBLAST_FIRST_PULSE_20261213/masswork.md) uses only these estimates, the initial derivative bound, the momentum cutoff, $\langle|Y|^2\rangle=|y|^2$ and $1-Z_E\ge.96$. Its ball estimates hold for translated balls of any displacement. In particular, for every prefix,
$$
 \int M\alpha'\,d\eta\le 1.4\times10^{-11}\sqrt S+1.9\times10^{-6}S.
$$
This and the global bound $|g|<1.87$ hold independently of any smallness condition on $Q_+$ after contact.

**The finer scalar bounds are conditional on the energy of the waves and charges.** On any prefix where $Q_+\le4.5\times10^{12}$ we have $r_+<9.1\times10^{-13}$ and $|\mathcal T_+|<3\times10^{-10}$. The change in scalar acceleration from the terms $-3Hu-\epsilon Bx\cdot y/\alpha^4$ is bounded by
$$
 3(.03)(.168)+5201360000\,(9.1\times10^{-13})/.97<.02 .
$$
We used $|x\cdot y|\le Q_+/\sqrt{1-Z_E}$. Also $|Hu|<.006$. The [archived scalar recursion](../HDBLAST_PAIR_SOURCE_20261213/previous/excursion.py) takes only these allowances, the scalar boxes and the prescribed inputs. Its interval bounds hold through any such prefix by truncating the final segment. It follows that $V_-g<.102$, $V_+g<1.98$ for downward and upward variation. The bound $u>.118$ holds on the part of that prefix with $s\ge300000$, and $.000209<\phi(T)<.000272$ if it reaches $T$. For the slowly varying approximation $h$ of [the reference state analysis, Section 2](../HDBLAST_FIRST_PULSE_20261213/relative.md), the omission from $\dot H+2H^2$ is below $10^{-8}$ by the density, trace, gap and $2\xi\dot H$ bounds. Hence $|m''-h|<1.5\times10^{-26}$ and $|m''(0)|<10^{-19}$. The other hypotheses of a particular growth argument must be checked separately.

For example, put $W=x(0)\cdot A+\tfrac12 A\cdot cA$, so $W'=x\cdot y$ for signed as well as positive $c$. Because $g(0)=0$, integration by parts bounds the scalar work by
$$
 \int_0^\eta g\,dW=\int_0^\eta[W(\eta)-W(z)]\,dg(z)
 \le1.98(\max W-\min W).
$$
The positive variation multiplies at most $W(\eta)-\min W$ and the negative variation at most $\max W-W(\eta)$. Up to a trial impulse $|A|=R$, let $N_*$ be the largest positive index plus the largest absolute negative index, counting a missing helicity as zero. Then the range is at most $2|x(0)|R+5.65\times10^{-9}N_*R^2/24$. Combining the two work estimates gives
$$
 S\le2\times10^{-28}+1.98(\max W-\min W)
       +1.4\times10^{-11}\sqrt S+1.9\times10^{-6}S.
$$
A proof using this inequality must stop at the first potential exit from the assumed energy range and rule it out, or state the result only on that prefix. None of the contraction or signal comparisons in Sections 2 and 3 relies on this conditional step.

Run **python -I -B model.py** alongside the sibling research directories for the input, arithmetic and scalar checks.
