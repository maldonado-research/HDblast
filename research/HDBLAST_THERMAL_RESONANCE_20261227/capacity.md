# How many independent resonator amplitudes does the changing launch need?

[Study](README.md) · [Rational checks](capacity.py) · [Earlier coherent solution](../HDBLAST_RESONATOR_BUDGET_20261227/coherent/README.md) · [Thermal covariance model](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md)

On the first 0.008 model time units after age 0.10001, a bank limited to **1,203 complex resonator amplitudes per spherical harmonic copy and scalar species** cannot reproduce the two total powers. The count is across both branches together. It concerns a prescribed control law, with no demand on the angular pattern. Extending the covariance and launch assumptions to age 0.14001 raises the necessary cap to **1667** by the final argument below. The [angular test](angular.md) uses different assumptions. The [frequency count](bank.md) counts distinct centers at fixed direction instead of amplitudes at fixed harmonic degree.

## Inputs and scope

Use source proper age with light speed and the anti-de Sitter radius set to one. From empty at zero age require the prescribed, optionally smoothed, total power $J$ split equally between two branches with energy lifetimes $T=\tau,2\tau$ and $\tau=0.00016$. Let $s_0=0.10001$, $D=0.008$, $I=[s_0,s_0+D]$ and $J_*=J(s_0)$. Before the end of $I$, $J$ is nondecreasing. On $I$, $J\le1.006 J_*$. Limit the instantaneous incident power to $X\le1.2628J$ there.

The [earlier cone calculation](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md#two-estimates-from-the-early-shell) gives this last limit for one use of the incident thermal field. The arithmetic here extends the interval by evaluating the [source solution](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) at effective ages 0.05 and 0.05801. The minimum thermal count parameter is above 70000, $0<J_0'/J_0<0.70$, and $f$ increases. The same padding for the cone sum and for smoothing of width up to $10^{-5}$ gives $X/J<1.262734$.

An additional **unequal-time** hypothesis concerns the complex input to each row, including all preparation through the launch. For a harmonic of degree $n-1$ let
$$
 Q_m=10^{-8}+1.25 f(s_0+D),\qquad
 w_m=1.8\Theta_m Q_m^{1/3},\qquad \Theta_m=1.41\times10^6,\qquad
 \lambda_n=\Theta_m b_0(\sqrt{n^2-1}/w_m),\qquad b_0(x)=x/(e^x-1).
$$
For every deterministic square-integrable test function $\phi$ require
$$
 \mathbb E\left|\int \phi^*(s)x_n(s)\,ds\right|^2 \le \lambda_n \int|\phi|^2ds .
$$
Inputs are in energy units per temporal mode with Fourier measure $d\omega/(2\pi)$. This holds for independent stationary thermal inputs at the upper temperature in the enlarged cone followed by deterministic contractive processing preserving degree. It includes any deterministic phase modulation of a row. It need not hold for a prepared coherent field or routing which merges different harmonic degrees. No independence of different output rows is needed.

Write $\mathcal N=6\pi\,800/[1.8^3(10^6)^5 I_4]$ for the species and area normalization of the earlier model. With multiplicity $n^2$ the [thermal upper sum](../HDBLAST_RESONATOR_BUDGET_20261227/resonator.md#a-separate-mode-count-at-the-shorter-setting) yields
$$
 \mathcal N\sum_{n\ge2}n^2\lambda_n
 \le\mathcal N\Theta_m w_m^3
 (I_3+4I_2/w_m+4I_1/w_m^2+8/(3w_m^3))<\eta J_*,\quad \eta=5.237\times10^{-6}.
$$
Here $I_j=j!\,\zeta(j+1)$. The instantaneous temperature alone does not imply this history constraint.

## Why the states have to change slowly

The measured power must equal the sum of the individual row powers, with orthogonal outputs and no attenuation afterward. All norms below include the statistical mean, weights and multiplicities. Each row has one complex amplitude $h$. Demodulate the row by its deterministic pole phase. This allows changing detuning in the energy envelope model. Let $u=1/\sqrt5$, $b=2u$. Then
$$
 T h'=-h/2+u x,\qquad y=d x+(bc-du)h=k h+pT h',\qquad
 p=2d/b,\quad k=bc+0.3p .
$$
The sign of $y$ has been reversed for convenience. The other field returns to the source. The two outputs before a real rotation are $x-u h,-b h$, so the energy balance is $T(|h|^2)'=|x|^2-|x-u h|^2-b^2|h|^2$.

Use either the constant rotation $d=2/(5\sqrt5)$ or the following time-dependent law in each branch, common to its rows. Put $m=1+TJ'/J$, $A=m/(2u)-u$, $r=\sqrt{A^2+b^2-1}$, $d=(1-b^2)/(A+br)$, $c=\sqrt{1-d^2}$. This is the earlier coherent power control. Since $m\ge1$, $0<p\le0.4$, $k\le1$ and $p/k\le0.4$. Indeed $k=b\sqrt{1-p^2/5}+0.3p$ increases to one and $k/p$ decreases. The variable law satisfies $k+pTJ'/(2J)=1$. The constant law has the left side at least one.

For a branch write $P=\|h\|^2$, $Y=\|y\|^2=J/2$, $g=T^2\|h'\|^2$. The norm derivative satisfies $pT(\sqrt P)'+k\sqrt P\le\sqrt Y$. The prescribed $\sqrt Y$ is a supersolution of this inequality. If smoothing introduces a pure delay, keep the states empty until the first positive output. Comparing from any later age and taking that age down to the onset proves $P\le Y$ from empty, even when $p$ tends to zero at launch. At zeros of the norm use the one-sided norm inequality. Thus the following identity costs at least the indicated amount in each branch.
$$
\begin{aligned}
 0.8X_i-Y
 &= (2/(kp)-1)(Y-P)+2(1-k^2)P/(kp)+(4-2p/k)g\\
 &\ge 4(Y-P)+3.2g .
\end{aligned}
$$
It follows by expanding $0.8X_i=\|h+2T h'\|^2$ and $Y=\|k h+pT h'\|^2$. On $I$, summing gives $\sum_i(Y_i-P_i)\le0.00256J$ and $\sum_i g_i\le0.0032J$. The small difference between the available and required input leaves little room for rapid motion of the amplitudes.

## Two observation windows

Use concentric intervals $I_i$ of lengths $L_1=D/2$ and $L_2=D$, centered at the midpoint $a$ of $I$. Let $\bar h_i$ denote the time mean on each. Integrating the squared differences between all pairs of times and applying Cauchy–Schwarz gives
$$
 \int_{I_i}\|h_i-\bar h_i\|^2 ds
 \le \int_{I_i}\frac{(L_i/2)^2-(s-a)^2}{2T_i^2}g_i(s)\,ds .
$$
Indeed each pair $t<v$ contributes at most $(v-t)\int_t^v\|h_i'\|^2ds$ divided by $L_i$. The slow kernel dominates the fast one everywhere when both are extended by zero. Their combined variance is thus at most $1.006(0.0032)J_* D^3/[12(2\tau)^2]$. The integrated state norm summed over the two intervals is at least $(0.75-0.00256)DJ_*$.

There is also an upper bound on the means. The map from $x$ to $h$ is $b$ times convolution with $K_T(t)=e^{-t/(2T)}/(2T)$ on $t\ge0$ and zero otherwise. Its kernel autocorrelation without $b$ is $e^{-|t|/(2T)}/(4T)$. Integrating it over two copies of an interval of length $L$ gives
$$
 \|K_T^*{\bf1}_{I_i}\|_2^2/L=1-(2T/L)(1-e^{-L/(2T)})<0.920001 .
$$
This full-line bound permits prehistory. Setting the input to zero before launch can only reduce the norm of the effective test function. Both windows have $L/(2T)=12.5$. By the covariance cap each row contributes at most $0.8(0.920001)\lambda_n$ to $L_i\|\bar h_i\|^2$ before normalization.

If at most $M$ labeled rows cover both branches per harmonic copy and species over the history, the resulting necessary inequality is
$$
 M\ \ge\
 \frac{D\left[0.75-0.00256-1.006(0.0032)(D/(2\tau))^2/12\right]}
 {0.8(0.920001)\eta}>1203 .
$$
Time sharing with resets or injecting new independent initial states requires a fresh count. A uniform cap of 1204 might still fail. The count does not require every harmonic to carry this many rows.

## Comparison with a stationary bank

Separately freeze the source at $s_0$, take the constant rotation and assume stationary row spectra bounded by $\lambda_n$ for the cone at that age. Then $\eta_0=5.11\times10^{-6}$ suffices. The [gain](bank.md) is $F(v)=0.032+0.768/(1+v^2)$ with $v=2T_i(\omega-\Omega)$. Set $b_1=0.1579,b_2=0.199172$ and $\alpha_i=F(b_i)$. Each row transmits at most $\alpha_i$ times its input plus the integral of the positive part of $F-\alpha_i$ against the maximum spectral density. Dividing by $\alpha_i$, summing and using the joint row limit gives
$$
 \sum_i\frac{1}{2\alpha_i}-1.2628
 \le M\max_i\frac{\eta_0[(0.032-\alpha_i)b_i+0.768\arctan b_i]}{2\pi T_i\alpha_i}.
$$
The [arithmetic](capacity.py) gives $M>2035$. This comparison assumes a steady state over the whole past. It cannot replace the finite launch proof.

## A longer test that allows the temperature to change

**A uniform joint cap must reach 1667** if the same launch and covariance assumptions hold through age 0.14001. Use $L=0.04$ starting at $s_0$. The [exact checks](capacity.py) extend the cone to $s_0+L$ in $\lambda_n$ and give $\eta_L=5.780\times10^{-6}$ in place of $\eta$, $J\le1.03J_*$ and $J'/J>0.39$. The latter follows from $16\Sigma-g_{\rm shell}>0.39$ throughout the unsmoothed interval and survives positive averaging. The local incident bound still uses the instantaneous cone.

Use $\psi=\sin(\pi(s-s_0)/L)$ on the interval and zero outside, $N=\int\psi^2 J\,ds$, $d_i=Y_i-P_i$. Then $\sum d_i+0.8\sum g_i\le0.00256J$. Expand $0.8X_i$ once more and eliminate $\sum d_i$ from the right with this bound. This yields
$$
 4.8\sum g_i\le0.0128J-3\tau J'+2\sum T_i d_i'.
$$
Weight with $\psi^2$ and divide by $N$. Integrating the last term by parts costs at most $8\tau(0.00256)(1.03)/L$, since the falling half of $\psi^2$ has variation one and $N\ge LJ_*/2$. Hence $\int\psi^2\sum g_i\,ds/N<0.002646$.

Set $a_i=\int\psi^2 P_i\,ds/N$ and $E_i=T_i^2\int\|(\psi h_i)'\|^2 ds/N$. The endpoints vanish. Expanding the derivative and integrating the cross term gives
$$
 \sum E_i=\int\psi^2\sum g_i\,ds/N+\sum(\pi T_i/L)^2 a_i
 <0.002646+2.5(\pi\tau/L)^2.
$$
Here $a_i\le1/2$ and $a_1+a_2\ge1-0.00256$.

Let $r_i$ be the average number of branch $i$ rows per copy, weighted by $n^2\lambda_n$ and species normalization. Then $r_1+r_2\le M$. Use the Fourier convention $\widehat f(\omega)=\int e^{-i\omega s} f(s)ds$. At **every** frequency, apply the unequal-time covariance bound to the adjoint filter acting on $\psi e^{i\omega s}$. Convolution with $K_T$ has norm at most one. Thus
$$
 S_i(\omega)=\|\widehat{\psi h_i}(\omega)\|^2/N
 \le0.8\,\eta_L r_i J_*\int\psi^2 ds/N\le0.8\,\eta_L r_i=:C_i.
$$
The norm includes the ensemble average. This argument allows frequencies to be correlated. By Parseval the mass of $S_i$ is $a_i$ in measure $d\omega/(2\pi)$. At fixed mass and ceiling, the smallest second moment comes from filling $[-\pi a_i/C_i,\pi a_i/C_i]$ up to the ceiling. Moving mass outside this interval only increases the moment. Thus
$$
 E_i\ge\frac{\pi^2 T_i^2 a_i^3}{3 C_i^2},\qquad
 M^2\ge\frac{(\pi\tau)^2(a_1+2^{2/3}a_2)^3}
 {3(0.8\eta_L)^2[0.002646+2.5(\pi\tau/L)^2]} .
$$
The second step uses Hölder's inequality on the sum of the two cubic terms. Its numerator is smallest at $a_1=0.5,a_2=0.49744$. The resulting lower bound on $M$ exceeds 1666.85. No construction attaining it is known here. The shorter test can still be used if a source changes its control or covariance after age 0.10801.
