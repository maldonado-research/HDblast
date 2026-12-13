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
