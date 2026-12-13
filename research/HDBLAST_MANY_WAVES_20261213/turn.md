# Can the shell turn outward during the incoming pulse?

**The shell is still contracting at the last sample of all four incident files.** This uses the [local shell model](model.md) with an arbitrary finite selection of orthonormal curl modes, either sign of curl and all the initial states allowed there. It requires no smallness assumption on the energy subsequently transferred into waves and charges. A separate local condition restricts where a later bounce could happen under the same laws.

| Input | Last proper time | Total incident integral through that time |
|---|---:|---:|
| Signal 0, 8192 | .00613925 | .01306820 |
| Signal 1, 8192 | .00613605 | .01312129 |
| Signal 0, 16384 | .00613823 | .01306821 |
| Signal 1, 16384 | .00613400 | .01312128 |

Entries are rounded. The [checker](turn.py) integrates the square of the linearly interpolated amplitudes exactly from the original binary inputs. Each history ends at its own last sample. These end times do not imply that the signal has switched off, and time is in the shell's proper-time units.

## 1. Extending the energy estimate

Let $t_f$ be that last sample. The conclusions up to $t_f$ use only the supplied input. For a separate continuation test, let the same equations continue to $T_*=.0145$ with a bounded piecewise continuous incident amplitude such that the **total from contact** satisfies $\int_0^{T_*}Fdt\le.01313$, $F=j_{\rm in}^2$. One example sets the incoming amplitude to zero after the file ends. There is no calculated source history for that extension.

We show that throughout the available interval the shell contracts and the field cannot reach the top $v=\phi/.0012=1$ of the specified potential. Provisionally stop at the first $v=1$, $H\notin(-.03,0)$ or $E_+=.0132$. While $v\le1$ the cubic potential is nonnegative even for negative $v$. Thus $|u|<.168$ and $|\phi|\le .168 T_*$. We have $\alpha>1-.03T_*>.9995$, $a>4.696$. The global [contraction calculation](model.md) still gives $|\mathcal T_+|<4\times10^{-5}$ and
$$
 E_++\int P_r\,dt\le
 \frac{5\times10^{-53}+.01313+.03T_*(4\times10^{-5})}{1-.18T_*}<.0132,\qquad
 -.14-F-P_r<\dot H<.009-.99999F .
$$
The lower derivative bound and $\int(F+P_r)dt<.0264$ give $H>-.03$. Up to .002 the previous proof gives $H<0$. At and after .002 the input already received exceeds .0130065. Hence $H<-.0129$ throughout the remaining modeled interval, with **$H(t_f)<-.013058$** by the individual fluences above. This excludes an exit through either limit on $H$. For jumps in the continued input these are integral arguments using the derivatives almost everywhere.

## 2. Minimum travel time of the scalar

Let $E_b=.0132$ and define, for $0\le z\le1$,
$$
 L(z)=.0012\int_0^z
 \frac{dw}{\sqrt{2[E_b-.01272w^2(3-2w)]}} .
$$
Where $0<v<1$,
$$
 \frac{dL(v)}{dt}\le\frac{|u|}{\sqrt{2(E_b-V)}}
 \le\sqrt{\frac{E_+-V}{E_b-V}}\le\sqrt{E_+/E_b}\le1 .
$$
For $v\le0$ use $L(\max(v,0))$, with zero derivative on that part almost everywhere. The field can move backward. The bound does not require monotonic motion.

The [first moment estimate](model.md) gives $\int_0^{.002} E_+dt<1.859\times10^{-5}$. Cauchy–Schwarz bounds the first .002 of progress in $L$ by $\sqrt{.002(1.859\times10^{-5})/E_b}<.00168$. Thus, for later times, $L(\max(v,0))<t-.00032$. The checker sums 8192 lower rectangles, with inverse square roots rounded down, using monotonicity of the potential up to its maximum. We find

* $L(.65)>.005877$, hence $v<.65$ through every last file sample.
* $L(.788)>.008067$, hence $v<.788$ through .00838 if the continuation applies.
* $L(1)>.014222$, hence $v<1$ through .0145 under the same assumption.

No first exit remains. This extension keeps the original cubic potential on the entire visited range. None of the post-.002 arguments extends the early scalar acceleration enclosures or the spectral energy ceilings to later times.

## 3. A necessary condition at a possible first bounce

This local calculation uses no assumption about the duration of the drive or its total flux. Consider a regular first zero of $H$ after contraction, with $\dot H\ge0$, $10^{-4}\le\alpha\le1$, and $0\le v\le1.5$. Keep the same constitutive laws, cutoff, and constraint error. In particular $0\le V\le p=.01272$. This is a test at a possible future state. We have not proved existence of a continuation to it.

At $H=0$ set $z=e-V=u^2/2+r_+\ge0$. Completing the square in the exact acceleration equation gives
$$
 [1+2\xi(1+e)]\dot H=
 -a^{-2}+4V+2V^2-2z^2-(1+e)u^2
 +(1+e)\mathcal T_+ +2\Delta-F-P_r.
$$
The coefficient on the left is positive. Write $h=1/\alpha$ and $k=.000314$. The mass inequality holds for every translated canonical ball, giving
$$
 |\mathcal T_+|\le.028 K\sqrt{\epsilon r_+}/\alpha \le kh\sqrt z.
$$
Even allowing the most favorable sign of the charge trace, its contribution with the quadratic term satisfies
$$
 \begin{aligned}
 (1+e)\mathcal T_+-2z^2
 &\le [kh(1+p)\sqrt z-z^2]+[kh z^{3/2}-z^2]\\
 &\le 3[kh(1+p)/4]^{4/3}+\tfrac{27}{256}(kh)^4 .
 \end{aligned}
$$
The last line maximizes each bracket separately. For $1\le h\le10^4$ that line plus $2|\Delta|$ is below $.0000105h^2$. Using $a_0<4.7$ yields a necessary condition,
$$
 \boxed{4V+2V^2>.0452588/\alpha^2+(1+e)u^2+F+P_r.}
$$

This has four simultaneous consequences on the stated branch,
$$
 \alpha>.94,\qquad V>.01125,\qquad
 .788<v<1.19,\qquad (1+e)u^2+F+P_r<.006 .
$$
A first bounce on that branch would have to occur before the radius fell by 6%, with the scalar close to the top of its potential. The sum of incident and reflected flux enters with a negative sign in the acceleration. At a fixed state this sum is minimized at $j_{\rm in}=b_s u/2$, since $F+P_r=2(j_{\rm in}-b_su/2)^2+(b_su)^2/2$. Earlier forcing can still change the state. The inequality gives a rejection test only. Other potentials, negative scalar excursions, smaller radii or different matter laws require separate analysis.

## 4. How long would it take to stop shrinking?

The local test permits radii arbitrarily close to the initial value. We can exclude those radii by using the rate of contraction already reached at the end of each input.

Suppose there is a regular first turn at $t_b$ as in Section 3. Put $b=.013058$. Since $H(t_f)<-b$, there is a **last** time $t_s$ between the end of the input and the turn with $H(t_s)=-b$. The following test assumes the same equations, with no impulses in $H$, and $0\le V\le p$ throughout $[t_s,t_b]$. For example, the scalar may stay in $0\le v\le1.5$ on that interval. There is no integral cap on later forcing. We need no potential bound in the gap between $t_f$ and $t_s$.

Write $A=.0452588$, $C=4p+2p^2$, $d=\xi H^2$, $z=u^2/2+r_+$, so $e=V+z-d$. On this interval $\alpha_b\le\alpha\le1$ and $-b\le H\le0$. Thus $0\le d<2.2\times10^{-48}$ by the fixed coefficients. In the [acceleration equation](model.md), completing the same square away from the turn now gives the terms
$$
 -2(e-V)^2-4d(1+e)=-2z^2-4d(1+V)+2d^2\le-2z^2 .
$$
Since $0<1+e\le1+p+z$, the trace argument in Section 3 still applies. Dropping the nonpositive velocity and flux terms yields
$$
 \mathcal D\dot H<R,\qquad
 \mathcal D=1+2\xi(1+e)\ge1,\qquad
 R=C-A/\alpha^2-2H^2 .
$$
At the turn $R>0$ by Section 3. At every preceding time in this interval with $H<0$,
$$
 \dot R+(4H/\mathcal D)R\le 2AH/\alpha^2<0 .
$$
Multiplication by the positive integrating factor shows $R>0$ throughout, even with piecewise continuous forcing. This sign is needed to conclude $\dot H<R$.

Use elapsed proper time $s_*=t-t_s$ and set $y=(\alpha/\alpha_s)^2$, $\alpha_s=\alpha(t_s)$. Then
$$
 y(0)=1,\qquad \dot y(0)=-2b,\qquad
 \ddot y=2y(\dot H+2H^2)<2Cy-2A_s,\qquad A_s=A/\alpha_s^2 .
$$
With $k=\sqrt{2C}$ the solution for equality is
$$
 w(s_*)=A_s/C+(1-A_s/C)\cosh(ks_*)-(2b/k)\sinh(ks_*) .
$$
Both $w-y$ and its derivative are strictly positive for positive elapsed time, by integrating the positive residual $2Cy-2A_s-\ddot y$ against $\sinh(k s_*)/k$ and $\cosh(k s_*)$ as convolution kernels. At the turn $\dot y=0$ requires $\dot w>0$. Hence
$$
 C-A_s>bk,\qquad
 \alpha_s>\sqrt{A/(C-bk)}>.98104 .
$$
In particular the shell cannot recover under these hypotheses if it has already lost 2% of its radius when it last reaches $-b$.

For bounds independent of $\alpha_s$, replace $A_s$ by $A$ in the comparison. This increases or preserves both upper bounds. The revised comparison reaches its minimum at $s_0=k^{-1}\operatorname{atanh}(bk/(C-A))$. The shell must still be shrinking then. Evaluating the comparison there gives
$$
 \boxed{\begin{aligned}
 t_b-t_f&>t_b-t_s>s_0>2.72817,\\
 .9401<\sqrt{A/C}&<\alpha_b
 <\sqrt{\frac{A+\sqrt{(C-A)^2-2Cb^2}}{C}}<.98310 .
 \end{aligned}}
$$
For the lower radius bound use $R(t_b)>0$. For the upper one use $\alpha_b^2<\alpha_s^2 y(s_0)\le y(s_0)$. The [checker](turn.py) uses rational comparisons and the first 16 terms of the positive series for the inverse hyperbolic tangent.

This time is in **proper model units after the end of the input**. It exceeds 440 times the length of even the longest supplied record. It is a lower bound on the time a hypothetical turn would need. We have no simulated history extending that far. Changing the acceleration law, leaving the potential range during the final interval or admitting an impulsive jump can invalidate this conclusion.

**A second way to rule out a turn.** The same derivation applies starting at a last crossing of $H=-.01858$ if one occurs, with the same restrictions from that crossing to the proposed bounce. The coefficient bound still holds since $.01858<.03$. But $.01858 k>C-A\ge C-A_s$, violating the necessary inequality. Reaching that rate would preclude recovery while the assumptions persist. The archived bounds do not establish that it is reached.
