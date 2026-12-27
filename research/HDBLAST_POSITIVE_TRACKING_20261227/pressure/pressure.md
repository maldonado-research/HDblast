# The pressure limit occurs during launch

[Study](../README.md) · [Rational checks](pressure.py) · [Port capacity](../capacity/capacity.md) · [Earlier storage law](../../HDBLAST_RADIATION_STORAGE_20261226/budget/budget.md)

**With the corrected input, the shorter lifetime passes the local reserve test through 0.000162313989 and fails from 0.000162313991.** The limiting event is just before full power, before any steering. The numbers are in emitter proper time in units of the anti-de Sitter radius with light speed one. The narrow enclosure describes the specified equations. It carries no physical precision beyond the assumed constitutive laws.

The original passive feed assigned the target angular shape to the input. This calculation instead inverts the residence law at every angle, clips its negative part and restores the prescribed input total. It gives a different launch history of normal stress. The [earlier estimate](../../HDBLAST_RADIATION_STORAGE_20261226/budget/budget.md) near 0.000162208 pertains to the original feed.

## Force and energy

Use the [stationary junction model](../../HDBLAST_JOINT_EMISSION_20261219/junction.md) through age $s=0.80$. For readability, $T$ below denotes either residence time $\tau,2\tau$. Temperature is $T_{\rm mat}$. Let $F=J\rho_s$ be the target power per area and per $dq$, with $q=\sin^3\theta$. Normalize each branch temporarily to the full current. Its signed input is $g_T=F+T\partial_s F$, its nonnegative replacement is $h_T=[g_T]_+\int g_T\,dq/\int[g_T]_+\,dq$ and its output solves $TY_T'+Y_T=h_T$ from empty. At zero current use the continuous launch limit. Primes on source quantities mean proper-time derivatives. Each physical branch uses half the normalized input and output.

Retain the earlier definitions
$$
 w=\sin^2(5\pi s)\ \ (0\le s\le0.10),\quad w=1\ \ (s>0.10),\quad
 \xi=\int_0^s w(t)\,dt,\quad e=1.8,\quad A=\sqrt{1+e^2},\quad g=3A/e-e/A,
$$
$$
 \Sigma_i=\frac{A-\sqrt{A^2-8/e^2}}{2e},\quad
 \Sigma=\frac{g}{8+(g/\Sigma_i-8)\exp(g\xi)},\quad b=A-2e\Sigma,\quad
 K=\frac{e}{6b},\quad J_0=\Sigma(g-8\Sigma),\quad J=wJ_0=-\Sigma'.
$$
The steering coordinate $a$ vanishes through age 0.52. We use $0\le a\le0.004$ and $|a'|<0.132$, including both [steering pairs](../../HDBLAST_CAUSAL_STEERING_20261226/phase.md). For uniform target quantile $u\in[0,1]$, set
$$
 q=\ell+fG(u),\quad \ell=10^{-8}+[a(2-a)]^{3/2},\quad
 G(u)=u+\frac{u^{1/3}+1-(1-u)^{1/3}}8,\qquad
 f=\frac{1.01J_0}{800(\Sigma/0.10278215)^{5/2}}.
$$
Write $D(q)=1-\sqrt{1-q^{2/3}}$, $d=\int_0^1 D(q)\,du$, and $J\bar d=\tfrac12\sum_T\int D Y_T\,dq$. Angular corrections change the normal stress $J(1-\bar d)$. Because the integrated output stays $J$ in each normalized branch, the total stored radiation is still $B=3\tau J/2$. Assume its surface pressure is $B/3$. The work store $V$ has pressure $-V$, the material $U$ has pressure $U$ and the steering reserve is $R=0.000005$. The junction and energy balance require
$$
 V_*=K[J_0-J+J\bar d],\quad p_e=\Sigma-2V_*,\quad
 V=V_*-\tau J/2\ge R,\quad U=\Sigma-V_*-\tau J,\quad
 U'=-P-V',\qquad P=J+3\tau J'/2.
$$

## Why the launch gives a sharp cutoff

At age 0.10 all previously populated directions satisfy $D<0.000803$. Even this coarse support test gives $\tau\le2(K\bar d-R/J)<0.000302$. For all remaining candidates, $T<0.000604$. Since $J'/J\ge-2.56$, $0\le f'/f<3.84$ and the band expands without vacating any directions through age 0.52, the [signed input test](../../HDBLAST_RADIATION_STORAGE_20261226/obstruction/obstruction.md) gives $g_T\ge0$ then. In particular $1+TJ'/J>3Tf'/f$. Thus $Y_T=F$ exactly before steering and $\bar d=d$. There is no initial mismatch to estimate.

Define $H=Kd-R/J_0$, $W=K-R/J_0$. For $0<s\le0.10$, write $y=0.10-s$. Then
$$
 (V-R)/J=H(\xi)+W(\xi)\tan^2(5\pi y)-\tau/2.
$$
After turn-on this reduces to $H-\tau/2$ until steering starts. Put $k=3g/2-4\Sigma$, $Z=16\Sigma-g$, $X=2eJ_0/b$. For this unsteered segment the derivatives satisfy
$$
 H_\xi=K(d_\xi-Xd)+RZ/J_0,\qquad
 d_\xi=\frac{k}{3}\int_0^1\left(2D+\frac{D^2}{1-D}
 -\frac{10^{-8}q^{-1/3}}{1-D}\right)du .
$$
Using $q\ge fu$ bounds the integrated last term in magnitude by $3\cdot10^{-8}/[2 f^{1/3}(1-D_{\max})]$. Throughout full power before steering, this is below $0.001d$ since $d\ge0.3 f^{2/3}$. Thus $(Kd)_\xi>1.4 Kd$ there, and $1.4 Kd$ already exceeds $2.56R/0.13$ at $\xi=0.05$. Since $J_0>0.13$, $H$ increases after turn-on.

At $\xi=0.05$ the checker encloses $d$ between 0.00048561608081 and 0.00048561608106. The partitions of $u$ use the points $(i/16384)^3/2$ and their reflections about $1/2$. On each cell, concavity of $D$ gives an upper bound at the mean $q$ and a lower bound from the chord evaluated at the same mean. The cell mean follows from the primitive
$$
 \int G\,du = u^2/2+u/8 +3[u^{4/3}+(1-u)^{4/3}]/32.
$$
All square and cube roots are bounded on integer grids. The exponentials of arguments below two use a degree-24 Taylor sum and twice the first omitted term for the upper remainder.

* During turn-on, $H_\xi<0.0005$ and $W>0.219$. For $y\ge10^{-5}$, the positive quadratic $0.219(5\pi y)^2$ already exceeds $0.0005y$. Use $0.05-\xi\le y$ to see that these ages cannot lower the cutoff below its full-power value.
* For $y<10^{-5}$, bracket the state by $\xi=0.04999,0.05$. The derivative above gives $d_\xi<2.05d$, so $d\ge d(0.05)(1-2.05\cdot10^{-5})$ in effective time. Substitution yields $0.0001762<H_\xi<0.0001766$ and $0.2196<W<0.2198$. Setting $H_*=H(0.05)$, the minimum of $2[H+W\tan^2(5\pi y)]$ exceeds
$$
 2H_*-\frac{0.0001766^2}{2(0.2196)(5\pi)^2}.
$$
* For an upper bound take $y=0.000001626$, so $0.05-\xi>0.999999y$ and $\tan(5\pi y)<5\pi y/0.999999$. Substitute the lower slope and upper $W$. The resulting upper bound is below $2H_*$. Hence the limiting age lies strictly before full power and within its last $10^{-5}$ time units.

These inequalities give the stated two-sided enclosure. At $\tau=0.00016$ the margin $V-R$ exceeds $1.5\times10^{-7}$ before steering. Use $J>0.13$ when $w\ge0.9$, and the direct term $KJ_0(1-w)$ for smaller $w$.

## Bounding the force once steering begins

For $\tau\le0.0001624$ the following bounds apply. Define the signed deficit error at the outlet and the scaled forcing at the inlet by
$$
 E_T=\int D(Y_T-F)\,dq,\qquad
 R_T=\frac{1}{TJ}\int D(h_T-g_T)\,dq,\qquad
 E_T'=J R_T-E_T/T.
$$
Here $T>0$, with the zero-lifetime case given by direct transmission. Let $r=\ell'/f$, $p=f'/f$, $r_*=\max(0,r,-r-5p/4)$. Only one edge can recede. The negative mass $N_T=\int[-g_T]_+dq$ from the [single-root formula](../../HDBLAST_RADIATION_STORAGE_20261226/obstruction/obstruction.md) is bounded by
$$
 \frac{N_T}{TJ}\le
 \max_{0\le v\le1/2}\left[\frac{r_*+pG(v)}{G'(v)}-(1/T+J'/J)v\right]\le c_T r_*,
 \qquad c_\tau=0.25,\quad c_{2\tau}=0.36 .
$$
The first inequality integrates the negative part from the receding edge to the first zero of the signed input. Use $G\le3vG'$ term by term and $r_*\le|r|<180$ since $f>0.000199$ for $s\ge0.52$. For $r_*>0$, divide by $r_*$ and put $x=v^{1/3}$. The remaining bound is
$$
 \frac{x^2}{x^2+1/24}
 -\frac{1/T-2.56-3(3.84)}{180}\,x^3<c_T .
$$
The script evaluates the first term at the right endpoint and the subtracted term at the left on intervals of width $10^{-4}$ through $x=0.4$. Beyond this point the subtracted term exceeds unity.

Clipping and normalization shift a total mass $N_T$ between two regions of the same angular band. Its range in $D$ is bounded by $5fD'(\ell)/4$ by concavity. Since $D'(\ell)|\ell'|\le|a'|$,
$$
 |R_T|\le(5/4)c_T|a'|,\qquad
 \frac{|E_T|}{TJ}\le c_T M,\qquad M=\frac{(5/4)(0.132)}{1-2(0.0001624)(2.56)} .
$$
The second inequality integrates the exponential response from zero error using $J(s-z)/J(s)\le \exp(2.56z)$. Averaging over both branches gives $|\bar d-d|<0.0000131$. At these ages $d\ge0.3f^{2/3}>0.00102$, so
$$
 V-R>0.13\left[\frac{e}{6A}(0.00102-0.0000131)-0.0001624/2\right]-R>0.000003.
$$
Thus steering cannot set a stricter cutoff here.

## Pressure rate and local entropy

The sign of the clipping correction matters for positive storage times. If $a'>0$, the lower edge recedes. Then $h_T-g_T$ is positive near the lower edge and nonpositive elsewhere, with integral zero. Thus $R_T\le0$. If $a'<0$, only the upper edge can recede and $R_T\ge0$. The part of $d'$ from $\ell'$ has the sign of $a'$ and is bounded by $|a'|$. Its sum with the average $\langle R_T\rangle$ is therefore also bounded in magnitude by $|a'|$. The remaining width contribution is below 0.0063 by the [earlier angular estimate](../../HDBLAST_CAUSAL_STEERING_20261226/source.md).

During steering the exact rate is
$$
 \frac{V_*'}{J}=K\left[Zd-X\bar d+d'+
 \left\langle R_T-\frac{E_T}{TJ}\right\rangle\right] .
$$
The last two terms together have magnitude below $0.132+0.0063+0.305M<0.1887$. Here $-1.536<Z<0$, $0<X<0.4$, $J<0.184$, $b>1.66$ and $d,\bar d<0.0052$. For the last bound apply Jensen at the mean $q=\ell+5f/8$ to obtain $d<0.00518$, then add the error bound. Hence $V_*'/J<0.0341$, $|V_*'|/J<0.036$ and $|p_e'|<0.198$.

Earlier, with $\bar d=d$, the rate for $J>0$ is
$$
 \frac{V_*'}{J}=K\left[(Z-X)(1-w+wd)-\frac{w'}{w}(1-d)+d'\right].
$$
During turn-on use $0<Z<0.70$, $w'/w\ge30(1-w)$, $|d'|<0.0063$ to get $V_*'/J<0.003$, negative for $w<1/2$. Multiplying through by $J=wJ_0$ removes the apparent divergence at launch. With $w'\le5\pi$ this gives $|p_e'|<2$. At full power before steering, $|V_*'|/J<0.007$ and $|p_e'|<0.21$.

The [actuator law](../../HDBLAST_CAUSAL_STEERING_20261226/actuator.md) gives drag heat $D_a/J<0.00254$ when active, zero before steering. Since $V'=V_*'-\tau J'/2$ and $P=J+3\tau J'/2$,
$$
 \frac{V'+D_a}{P}
 <\frac{0.0341+2.56\tau/2+0.00254}{1-3(2.56)\tau/2}<0.037.
$$
The numerator on the left is negative for $0<w<1/2$. At zero power use the zero rates. The [ports](../capacity/capacity.md) therefore provide enough local entropy removal for $T_{\rm mat}j_{\rm loc}\ge P+V'+D_a$. The result assumes independent intensity streams, reversible routing after injection, local return of unused thermal power, the stated material stresses and no additional work to switch the angular and spectral selector. No receiver equation determines this cutoff.

Run **python3 -IB pressure.py**. Assertions check the constants, angle integral, threshold, pressure-rate bounds and entropy demand with integer and rational arithmetic.
