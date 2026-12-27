# Selective delay can fit the frozen pressure budget

**Update.** Both examples fail once a [separate passive frequency sorter](selector.md) with the specified ports and pressure is charged to the shell. The examples below omit its energy.

**Sending only selected reflections through the line changes the pressure test.** Freeze the unsmoothed launch at source age 0.10001. Ideal lossless spectral sorting and a splitter *before* the line suffice to match both prescribed angular outputs within the instantaneous heat and pressure limits. One version needs no phase lock between passes. Another returns to the same row and tolerates small phase errors.

This is a stationary example with an already filled line and already populated resonators. It does not solve the changing launch from empty. It grants extra ports, ideal selectors, zero storage outside the rows and line, and local reabsorption of unused radiation. It does not establish reset entropy, control work or receiver heating.

## Frozen inputs

Use the [row and shell conventions](../../HDBLAST_THERMAL_RESONANCE_20261227/angular.md) with light speed and the anti-de Sitter radius set to one. All powers and inventories are per proper area. Let $C=800(\Sigma/0.10278215)^{5/2}$ be gross thermal capacity per $dq$. Require
$$
q=10^{-8}+1.01 JG(v)/C,\quad
G(v)=v+[v^{1/3}+1-(1-v)^{1/3}]/8,\quad
Y=\frac{C}{1.01G'(v)},\quad Y\,dq=J\,dv .
$$
Each branch receives half of this output at every direction. Equations below use total powers per $dq$ and apply separately with $Y,C$ both halved. The two branches keep the [original alternating carrier bands](../../HDBLAST_RESONATOR_BUDGET_20261227/split/split.md). No direction exchange occurs. Port rotations are lossless with vacuum on unused input channels. The outgoing normal momentum is the original integral of $\sqrt{1-q^{2/3}}Y$. All other routing is internal and stays on the shell. Assume the same pressure $B/3$ for the combined row and line inventory, as for isotropic massless excitations on the shell. A different line stress needs a new junction calculation.

The [pressure law](../../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) gives $0.00024347 < B_{\max}/J < 0.0002435$. With $d_{\rm ang}$ the mean outgoing cosine deficit, $K=1.8/[6(\sqrt{1+1.8^2}-3.6\Sigma)]$ and reserve $R=0.000005$,
$$
B_{\max}/J=3(Kd_{\rm ang}-R/J),\qquad U=\Sigma-KJd_{\rm ang}-2B/3.
$$
Even at the upper ceiling, $(U/\Sigma)^{5/2}>0.9993$. The factor $C$ uses gross density. To avoid circular dependence on the resulting inventory, take $U_{\min}=\Sigma-KJd_{\rm ang}-2(0.0002435)J/3$ and use a fixed spectrum at $\Theta=10^6\sqrt{U_{\min}/0.10278215}$, between 1350000 and 1410000. Once the resulting $B$ passes the pressure test, $U\ge U_{\min}$. Ideal passive attenuation with vacuum partners can then reproduce this spectrum mode by mode from the available material heat, returning unused power locally. The fresh input $W$ draws from this fixed spectrum. Total incident power $X$ includes any reused radiation.

Set $\tau=0.00016$, $T=\tau,2\tau$ and $\Delta=\pi/80000$. Use $u=1/\sqrt5$, $b=2u$, $d=2u/5$, $c=11u/5$. At angular frequency detuning $\delta$ let $\xi=2T\delta$. For incident amplitude $x$, the row amplitude $h_r=2ux/(1-i\xi)$ stores energy $T|h_r|^2$. The outgoing field $d(x-uh_r)+cbh_r$ and return $c(x-uh_r)-dbh_r$ give
$$
t=\frac{0.8+0.032\xi^2}{1+\xi^2},\qquad
r=u\frac{1-(11/5)i\xi}{1-i\xi},\qquad
|r|^2=1-t,\qquad
\frac{|h_r|^2}{t|x|^2}=\frac{1}{1+0.04\xi^2}.
$$
Here $t$ is the transmitted power fraction and $r$ the reflected amplitude divided by $x$. Route each spectral component to a row with $|\xi|\le0.1$ on every encounter. Then $t_0=0.80032/1.01\le t\le0.8$ and total row energy is at most $1.5\tau J$. A frequency grid spaced by 312.5 in proper angular frequency suffices for both lifetimes, with centers covering the retained spectrum. A grid of 256 midpoint bins per 80000 interval gives 36096 centers per branch over 282 intervals from 0 through 22560000. Frequencies below 136000 are blocked. All centers can be provided even where unused. Sorting is assumed free and the centers are separate resonators.

## Fresh power in each carrier class

Let $\eta=0.995$. We show that each branch can use $\eta C/2$ in the center, $0.05\le v\le0.95$. On the wings it can use $0.98C/2$, already more than $Y/(2t_0)$ since $1/(1.01G'(0.05)t_0)<0.926$. Thus formulas using $\eta C$ everywhere never actually demand it on the wings.

Use the [thermal harmonic count](../../HDBLAST_THERMAL_BANDS_20261226/modes.md), with continuous normal frequency and equal treatment of each multiplet. Set $h=(1.8\Theta q^{1/3})^{-1}$, $z_n=nh$, $x_n=h\sqrt{n^2-1}$ and $F_k(x)=x^k/(e^x-1)$. Here $h<0.0002$ throughout and $h<0.000031$ centrally because $q>0.05\times0.00005$ there. Each class selects one parity of $\lfloor\omega/80000\rfloor$, retaining $136000\le\omega\le22560000$. In thermal units this band contains $[0.2,16]$. Relative to $C(U_{\min}/\Sigma)^{5/2}$ the available power per class is $E/I_4$, with
$$
E=h^3\sum_{n\text{ in class}} n^2 x_n^2/(e^{x_n}-1),\qquad I_4=\int_0^\infty F_4(x)\,dx\in(24,25.125).
$$
For either parity, put $a=80000/\Theta\in(0.056,0.06)$. The alternating interval indicator minus one half has a periodic second primitive bounded by $a^2/16$. For the class starting at zero, take $x(x-a)/4$ on $[0,a]$ and its negative translated by $a$ on $[a,2a]$. Since $F_4,F_4'$ vanish at both endpoints of the half-line, the uncut integral differs from $I_4/2$ by at most $9a^2/16$. Indeed the series $F_4=\sum_{m\ge1}x^4 e^{-mx}$ gives
$$
\int_0^\infty |F_4''|\le2(16e^{-2}+432e^{-6})\zeta(3)<9,
$$
using the two extrema of the derivative of $x^4e^{-x}$ and scaling by $m^{-3}$. The variation of $F_4$ is below 10, since its sole positive maximum occurs at $x_*>3.92$ solving $4(1-e^{-x_*})=x_*$, with value $x_*^3(4-x_*)<5$.

The two tails outside $[0.2,16]$ cost less than 0.011 by integrating $x^3$ below and $x^4e^{-x}/(1-e^{-16})$ above. Retain only complete cells $[z_n-h,z_n]$ inside the selected intervals clipped to $[0.2,16]$. Their $x_n$ lie strictly inside. Discarded partial cells cost at most $2h(I_4/(2a)+10)$ since the sum of maxima over periods is bounded by the sum of period means plus total variation. Replacing the complete-cell integrals by right endpoints costs at most $10h$. The summand of $E$ is at least $h[F_4(z_n)-h^2F_2(z_n)]$, with $h\sum F_2(z_n)\le3+2h$ by unimodality. Hence independently for each class,
$$
E\ge I_4/2-9a^2/16-0.011-2h[I_4/(2a)+10]-10h-h^2(3+2h).
$$
The [checker](check.py) multiplies by the material correction and verifies both power claims. These are lower bounds on the accessible thermal spectrum under ideal selection, with no simultaneous allocation of a carrier to both branches.

## One extra encounter

Let $t_1$ be the fresh-spectrum mean transmission and $t_2$ the mean transmission of the reflected spectrum in a second row. Use
$$
W=\min(Y/t_1,\eta C),\qquad I=(Y-t_1W)/t_2.
$$
Split the first return before the delay. Send only $I$ through the line. At every angle $Y/(\eta C)<0.879$, so if $I>0$,
$$
\frac{I}{(1-t_1)W}\le \frac{0.879/t_0-1}{0.2}<0.55 .
$$
Absorb the unused first return and the entire second return locally, with total power $(1-t_1)W-I+(1-t_2)I=W-Y$. The incidence on the two rows is $X=W+I$. Outgoing powers add as $t_1W+t_2I=Y$ for orthogonal channels. The second row receives the delayed part of the first return with no additional thermal input. No independence is needed, but overlapping outputs in the same mode would require phase accounting.

A lossless stationary line stores $\Delta I$. Since $I\le[Y/t_0-\eta C]_+$, the integrated line input obeys
$$
\frac{\int I\,dq}{J} \le F(t_0),\qquad F(t)=\int_0^1[1/t-1.01\eta G'(v)]_+\,dv.
$$
The checker gives $F(t_0)<0.07991472$ and total $B/J<0.00024314$. At exact resonance the cost is $F(0.8)\approx0.07011271$. This is minimal among additive stationary encounters at the same fresh cap if every reuse traverses the delay, since $Y\le0.8(W+I)$. Delaying the whole return of every resonant row would instead cost $0.25\Delta J$ and violate the pressure limit.

## Return to the same row

A coherent version avoids a second outward label. Set
$$
z=\frac{[1-t_0\eta C/Y]_+}{0.975}<0.11,\qquad \alpha=5z.
$$
Direct fraction $\alpha$ of the reflected power into the line, absorbing the remainder locally. Set $z=0$ at zero output. A lossless mixer combines fresh amplitude $w$ and the delayed field,
$$
x=\sqrt{1-z}\,w+\sqrt{z\alpha}\,e^{i\theta}r x .
$$
The unused mixer output is locally absorbed. The loop is contractive because $\sqrt{z\alpha}<1$ and the bare reflection is passive. Choose a static phase per row canceling the carrier delay at the center. Put $a=|r|/u$ and $\phi=\theta+\arg r$. Then $1\le a<1.02$ and $|\phi|\le1.2|\xi|+\Delta|\delta|<0.14$ by the unit slope bound on arctangent. Component by component,
$$
\frac{|w|^2}{|x|^2}
=\frac{(1-az)^2+2az(1-\cos\phi)}{1-z}
\le1-z+\frac{1.02z(0.14)^2}{1-z}\le1-0.975z .
$$
Thus the spectrum can deliver at least $Y$ with $W\le\eta C$. Reduce the fresh power uniformly at each direction if necessary to match $Y$ exactly. The internal flight power is bounded by $I\le 1.04zX$ since $5(1-t_0)<1.04$. Net local absorption at the splitter and mixer is $W-Y$ by unitarity. The integrated line cost is at most $1.04F(t_0)/0.975$ in units of $J$, giving total $B/J<0.00024335$. This estimate assumes passive frequency sorting into distinct rows. A single common pole for the entire thermal spectrum cannot use this phase bound.

## Verification and limits

Run **python3 -IB check.py**. Supply the path to the [prior pressure checker](../../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.py) as an optional argument to regenerate the launch enclosure at effective age 0.05001. To verify $F(t)$, bracket the unique $v_*\in(0,1/2)$ with $1.01\eta G'(v_*)=1/t$. By symmetry $F=(1-2v_*)/t-1.01\eta[1.25-2G(v_*)]$. The checker bounds cube roots by integer cubes and uses rational arithmetic.

The previous [frequency test](../../HDBLAST_THERMAL_RESONANCE_20261227/bank.md) excludes small single-pass banks under a separate direct-power constraint. Here even the bare direct fraction $0.032$ is per row incidence. There is no additional requirement that its summed power be below $0.04008 J$. The [covariance test](../../HDBLAST_THERMAL_RESONANCE_20261227/capacity.md) counts amplitudes per harmonic copy across the history. The grid size in this example supplies no bound on state preparation or selector memory. Infinitely sharp frequency bins generally require nonlocal processing in time.

These stationary states have no net energy gain. The source loses $J$ after reabsorbing local returns and the external momentum flux matches the angular target. Exact stationary phase relations, negligible selector inventory and pressure, and prompt thermal reset have yet to be justified for the moving spectrum. In the coherent bound the remaining guaranteed inventory is only $0.00000012 J$. A causal frequency selector or the stress of a physical line could consume that allowance. The earlier finite-time exclusion assumed the incidence itself was thermally limited. The present test limits fresh power and counts the internal return separately.
