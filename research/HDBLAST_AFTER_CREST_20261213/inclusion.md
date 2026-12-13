# Enclosing the turn from the incident files

## 1. The physical assumptions

We start with the [finite shell equations](../HDBLAST_MANY_WAVES_20261213/model.md) at contact. The shell already exists and contracts. Keep each of the [four input files](../HDBLAST_PAIR_SOURCE_20261213/previous/inputs.zip) separate. The time $t$ in this calculation is proper time **from contact**, with $t=0$ at the first knot. Interpolate the signed amplitude $j$ linearly, then set it to zero immediately after the last sample, even when that sample is nonzero. The reflected flux continues. This continuation is an assumption. There is no backreaction on the prescribed emitter.

The initial scalar position and speed and the added radiation density are zero. Use the archived contact geometry with the indicated constraint error or the exactly constrained mass. Include either [a single mode](waves.md) with $K\ge3\times10^8 M_*+3$ or [two specified polar modes](pair.md) with $K\ge10^9$, using the preparation and subtraction ranges in those notes. In both cases $K\le2.5\times10^{10}$ is fixed. Both signs of curl are allowed. All bounds include either zero seed or nonzero seeds in the specified range. One common cutoff range for every case is $3.1\times10^9\le K\le2.5\times10^{10}$. The [exact Hopf symmetry](waves.md) extends the one-mode result to a larger space if the other modes remain unexcited by symmetry. We make no claim for unrestricted seed mixtures across that space.

Let $P=.01272$, $D=.0012$, $W=.00003$, $x=\phi/D$ and $z=(\phi-D)/W$. Take
$$
 V(\phi)=
 \begin{cases}
 P x^2(3-2x),&\phi\le D,\\
 (\sqrt{2P}-m S)^2/2,&\phi>D ,
 \end{cases}
\quad
 S=\begin{cases}Wz^3(1-z/2),&z<1,\\
 \phi-D-W/2,&z\ge1.
 \end{cases}
$$
Here $m$ sets the descent of the scalar potential, distinct from the Dirac mass. The value and slope match at both joins. The slope is locally Lipschitz. Varying $m$ changes nothing during the initial ascent at fixed damping and identical initial data. A larger $m$ gives a steeper initial descent outside the splice.

With $s=10^6\phi$, use $b=95(s^2+.01)^{-1/10}/(1+s^2/4761)$, $F=j^2$ and $P_r=(j-bu)^2$. Dots denote proper time derivatives. Add a fluid of pressure $r/3$ and assume
$$
 \dot r=-4Hr+\Gamma u^2,\qquad
 \dot u=2bj-(3H+b^2+\Gamma)u-V_\phi-f,\qquad \dot\phi=u.
$$
The constant $\Gamma$ transfers scalar energy to this fluid. Its gain cancels the damping loss in the total energy equation exactly. The fluid remains nonnegative. $f=\epsilon B\,x_{\rm mag}\cdot y_{\rm el}/\alpha^4$ is the wave force. The fluid has no specified particle content or temperature. It is separate from the wave and charged sector. The model contains no mechanism deriving $\Gamma$ from the latter.

## 2. Reduction to bounded errors

Set $L=1/a^2$, $Z=r+u^2/2$, $e_0=V+Z$. The equation enclosed by the program is
$$
 \begin{aligned}
 \dot L&=-2LH,\\
 \dot H&=-L-2H^2+4V+2V^2-2Z^2-(1+e_0)u^2-F-P_r+\delta_H,\\
 |\delta_H|&\le 4\times10^{-10},\qquad |f|\le 4\times10^{-9}.
 \end{aligned}
$$

To see the error budget, let $r_+$ here denote only the positive wave and charge density. Write $d=\xi H^2$, $e=e_0+r_+-d$. Completing the square in the signed acceleration law replaces $Z$ by $Z+r_+-d$, $e_0$ by $e$ and adds $(1+e)\widetilde{\mathcal T}+2\Delta$. The [wave bounds](waves.md) and [two-mode extension](pair.md) give $r_+<10^{-12}$, $|\widetilde{\mathcal T}|<2\times10^{-10}$ and $|f|<4\times10^{-9}$ with slack. Using $d<2.2\times10^{-48}$ and $|\Delta|<10^{-17}$, the error in $\dot H$ is at most
$$
 2(2\cdot.02+2\times10^{-12})(2\times10^{-12})+.04(2\times10^{-12})
 +1.02(2\times10^{-10})+2\times10^{-17}<4\times10^{-10}.
$$
No bound on derivatives of $f$ or of the trace is used.

These estimates are simultaneous. Stop provisionally at the first zero of $H$, violation of the [prefix conditions](waves.md), rejection checkpoint or time limit. Initially the input and state bounds are strict except for the starting radius ratio. Before a turn the radius decreases. While $E_+=e_0+r_+\le.02$, $|u|\le.2$, $-.03\le H\le0$, $\alpha\ge.94$, $0\le V$ and $|V_\phi|\le17$, the short wave bound applies through .055. Every calculation that continues beyond .055 verifies it has entered the descending quadratic before .03 and stays there with $|V_\phi|<.02$ on all steps touching or following .03. For the separate entry calculations the [quadratic comparison](decay.md) takes over before .03 and gives $|V_\phi|<.032$. Thus one may apply the nine-unit wave bound on every such prefix. The enclosures below verify the strict conditions throughout each tested interval, including $e_0<.019901$, so a first exit through the energy or other provisional limits is impossible. A record stopping below the crest by .048 uses only the short estimate. Regular continuation to the stated events follows as in the [finite model](../HDBLAST_MANY_WAVES_20261213/model.md) by the bounded coefficients, nonzero radius, finite cutoff and unitary charged evolution.

## 3. How the interval integrator works

The [driver](enclose.py) checks the input digest, reads the binary64 knots and passes their bits to the [C++ integrator](enclose.cpp). The binary values define the inputs. The decimal laws and parameter endpoints use rational enclosures. We assume IEEE binary64 arithmetic with default nearest rounding and gradual underflow. Each basic operation widens by one representable number in the appropriate direction. Intervals for square roots and the negative tenth power are validated by squaring and tenth-power inequalities, respectively. The library power is only a starting guess. The compiler flags disable fast math and contraction. The approach uses ordinary code and mathematical estimates without formal proof assistant verification.

For a step of length $h$ start with bounds on the absolute derivatives of $(L,H,\phi,u,r)$ of $(.004,1300,.2,6300,.1)$. These follow from the prefix conditions, $|j|<5$, $b<151$, $\Gamma\le2.2$ and $a_0>4.699$. In particular $|\dot H|<1300$ follows directly from the gravity equation and trace bound. Add $[0,h]$ times that box to the input state interval and intersect the velocity with $[-.2,.2]$. Three iterations intersect the result with the integral of the right side over the current box. At every iteration the box contains every solution up to a possible first exit within the step. We check the entire box, then use more accurate endpoint formulas.

* The $L$ and $r$ updates use the enclosed first derivatives. The position uses $\phi_0+h u_0+(h^2/2)[\dot u]$ with a derivative enclosure on the step.
* With endpoint amplitudes $j_0,j_1$, the exact averages are $\bar j=(j_0+j_1)/2$ and $\overline{j^2}=(j_0^2+j_0 j_1+j_1^2)/3$. For the mixed term $2jbu$ put $B=bu$ and choose a fixed midpoint $B_c$ of its range. Its mean is $2\bar j\,\bar B+2\overline{(j-\bar j)(B-B_c)}$. This retains possible correlation with the incident history.
* For the speed evaluate the smooth part at the starting state with $\bar j$. To control interval width, express $2b\bar j-b^2 u$ as $2b_c\bar j-b_c^2 u+(b-b_c)(2\bar j-(b+b_c)u)$ for fixed $b_c$. For the remainder, freeze the forcing at $j(t)$ while varying the state from the start to time $t$. The derivative along that path at a running time within the step is enclosed by
$$
 -3u[\dot H]+\big[2b_\phi(j-bu)-V_{\phi\phi}\big]u
 -(3H+\Gamma+b^2)[\dot u] .
$$
All entries range over the step. Integrating on the triangular time domain multiplies this interval by $h^2/2$. The separate additive error contributes $h[-4,4]10^{-9}$. At a join, use the hull of the one-sided second derivatives, valid almost everywhere along the path. Intersect the updated speed and expansion rate with the first-derivative enclosures.

Before the first step admitting $H=0$ the tubes are strictly contracting. From that step through the first endpoint with strictly positive lower bound on $H$, the entire rate derivative interval must stay positive. A trajectory still contracting at that endpoint would violate its enclosure. For paths crossing earlier only the tube through the first zero is needed. No bound on the expanding phase is assumed. We take the hull of the radius, speed, radiation, position and derivative across all candidate steps. A positive derivative at zero implies local expansion by regularity.

## 4. Interpreting the output

[enclosures.csv](enclosures.csv) lists 60 calculations. Each parameter range is an interval, including both endpoints. The five entry rows per input cover $[.75,1]$ with adjacent intervals of length .05. Each reaches the [entry conditions](decay.md) by time .021 while still contracting, for all $m\in[.08,.125]$. The analytic comparison then forces rejection by 8.82 more proper units. The direct checks at $m=.08,\Gamma=1$ intersect this result.

A **blocked** row certifies that the shell is still contracting and has reached a state with
$$
 C-A L/L_0 < -\sqrt{2C}\,H,\qquad C=.0512035968,\qquad A=.0452588 .
$$
The code makes the test harder by rounding $C$ up, $A$ down and the square root down. Here $L_0$ is the contact value. The reported upper time is a deadline for this checkpoint. To apply the [pressure inequality](pressure.md) suppose a regular first turn occurs later. Start at the last occurrence of the checkpoint value of $H$ before the proposed turn. The radius there is no larger, and $-.03<H\le0$ thereafter. The pressure test with ceiling $C$ contradicts recovery. This uses **the same gravity, $0\le V\le P$ from the checkpoint to the putative turn, and radius fraction at least $10^{-4}$ at the turn**. It does not assume the wave sector stays small afterward. Outside those conditions the future is unresolved.

The CSV rounds displayed bounds outward to six decimals. A blank means no bound is reported there. The peak column for the blocked split case is an upper bound over the whole calculation through its checkpoint. The [fraction checker](fractions_check.py) recomputes the reported radiation fractions from the rounded table, using $.15949<\sqrt{2P}<.15950$ and the full wave and subtraction errors. These are fractions of the instantaneous modified shell density. They do not measure the fraction of source energy made into heat.
