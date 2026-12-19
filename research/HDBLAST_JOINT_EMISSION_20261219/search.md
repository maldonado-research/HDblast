# Searching the whole interval of turns

[Study](README.md) · [Proof](comparison.md) · [Solver](joint.cpp) · [Data](cases.csv) · [Verification](verify.py)

For the [benchmark](../HDBLAST_SOURCE_PRESSURE_20261219/search.md) take $t_1=3.671418026706$ and $t_2=t_1+1$. The saturated reference has mean incident flux about $8.39788543331\times10^{-7}$. The goal is 1.0568242627433 times this mean. These digits identify the calculation, with no implied observational precision.

## Source proper time

The [previous solver](../HDBLAST_SOURCE_PRESSURE_20261219/search.md) gives the equations and interval bounds. Here $u$ is source proper time, $t$ is the age at which a ray reaches the wall, $Y=a^4\mathscr R$, $z=1/a$, $e=1.8$, $A=\sqrt{1+e^2}$ and $b=A-2e\Sigma$. The exterior mass is $\mu=e^2(A^2-b^2)$. Put $x=9/8+Yz^4+H$, $H=\sqrt{(9/8+Yz^4)^2-1-z^2+\mu z^4}$, $N=x/(zb)$ and $k=z/x$. Advance
$$
 \Sigma'=-J,\quad z'=-Hx/b,\quad Y'=2e^3bJ/x,\quad t'=N,\quad \xi'=\alpha/b .
$$
Primes use $u$. The initial mass is 8, $z=0.40539201703575862$, $t=Y=\xi=0$. At the end of the shared launch $u_*=0.50490940702548449$ and $t\simeq2.237742874$. The receiver-clock check instead traces the return.

During the pressure ramps $p_e$ is linear in $u$ and $J=3b(p_e-p_0)/e$ with $p_0$ the zero-power floor. If $(2c-1)J\le P$ initially, or when this event first occurs on the descent, switch to the entropy law. Integrate
$$
 (\log J)'=-[3A/e-e/A-16\Sigma+12V+6b(c-1)/e],\quad
 p_e=p_0+eJ/(3b).
$$
This follows by differentiating $J$ with $V'=(c-1)J$. Use either a constant allowance $c=C$ or the [spectral allowance](aperture.md), recovering $q=1-\exp(-x_{\rm cut})$ from $\operatorname{Li}_2(q)=\rho\pi^2/6$ with Newton iteration and a power series. The turn starts the rise at $P$. At full contact use $p_e=\Sigma$. In the free restart limit use entropy descent until opening followed by full power.

Compute incident flux, heat and work over the window from $z^4Y'$, $zY'$ and $HNzY$ respectively. Both faces contribute. Check $\Delta(zY)={\rm heat}-{\rm work}$. The density and yield ratios use the complete histories at closing. An increase in incoming flux over this window can coexist with a decrease in final stored energy.

Use step doubling and Richardson extrapolation of fourth-order Runge–Kutta, with launch steps at most $1/512$, then steps at most $\min(1,12/N)/n$. Reuse the common descent through the last accepted step before each turn. Redo partial steps when locating events by bracketed interpolation and bisection.

## Bounding missed turns

The [joint comparison](comparison.md) gives the same ordering of trials as the [earlier pressure search](../HDBLAST_SOURCE_PRESSURE_20261219/search.md). With turn ages $l\le r\le h$, the corresponding fractions obey $\alpha_l\ge\alpha_r\ge\alpha_h$. The full flux caps satisfy $E_l\le E_r\le E_h$. The depletion difference $m=\xi_l-\xi_h$ is nonnegative with $\dot m\ge(\alpha_l-\alpha_h)k_h$, and $\log(E_h/E_l)\le2.54m$. Hence, writing $m_i=m(t_i)$,
$$
 \Phi_r=\int_{t_1}^{t_2}\alpha_r E_r\,dt
 \le\min\{e^{2.54m_2}\Phi_l,\ \Phi_h+(E_h/k_h)(t_1)(m_2-m_1)\}.
$$
Both bounds use the mixed upper estimate $\int\alpha_l E_h\,dt$. The second subtracts $\Phi_h$ and uses decrease of $E_h/k_h$. Bisect the interval with largest upper estimate. Stop within the requested ratio tolerance of the best actual trial. A subsequent local refinement improves only the witness. This search permits multiple maxima.

A larger finite pressure rate strictly improves the optimum for $c>1$ by keeping the optimizing history to opening and increasing the rate on its still unfinished rise. This is the [previous strictness argument](../HDBLAST_SOURCE_PRESSURE_20261219/value.md) because the rise and cap obey the new inequality as well. The [capacity argument](aperture.md) gives strict increase in $K$ for $P\ge1.2$ and works also for increasing a constant $C>1$ there. These statements apply to the relaxed radial model.

## Reproduction

Run **python3 -IB verify.py**. It compiles the source with g++ in a temporary directory, repeats the 35 cases at $n=256,512$ with search tolerance $10^{-8}$ and checks 14 numerical crossings at $n=512$ with tolerance $10^{-9}$. For example at $P=2$, $K=31.3471873$ gives an upper estimate of 1.056824234 and $K=31.3478143$ a witness of 1.056824293. These straddle the benchmark. Compare the [receiver-clock stationary solutions](aperture.md) and [constant allowance matches](independent.md). The maximum change in the mean ratios on the grid was below $2\times10^{-12}$ locally. Roundoff, ODE integration and uncertainty in the launch are outside the search gap.

~~~sh
g++ -O3 -std=c++17 joint.cpp -o joint
./joint
./joint 512 1e-9 2 31.3475
./joint 512 1e-9 2 -5.50804
./joint 512 1e-9 inf 7.86679
~~~

The arguments are resolution, tolerance, $P$ and $K$. Negative $K$ selects the constant allowance $C=-K$. The supported grid concerns $K\ge2$ or $C>1$. At $C=1$ use the exact saturated history. In the CSV, turn, entropy contact and full contact are receiver ages, turn_u is source time. Blank entropy contact means no entropy-limited segment before the turn. Fractions use the instantaneous cap. The last two columns give the remaining upper estimate and number of bisections.
