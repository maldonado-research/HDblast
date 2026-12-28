# What receiver storage can hide

[Exact arithmetic checks](reserve.py)

The wall assigns part of its energy to radiation and holds the rest without pressure. A normalized radiation curve alone can be ambiguous. Expansion work supplies an independent test of its absolute scale, provided the bulk flux and geometry are also known. The argument applies to the degree-five experiment and to other angular sectors with the same spherical total stress.

## A calibration from the junction and the energy budget

Use wall proper time $\tau$, expansion rate $k=\dot R/R$ and energies per unit solid angle summed over the two identical faces. Write $E=R^3\rho$ for radiation, $W=2|X|^2$ for the reversible memory, $Y$ for a separate heat reserve and $T=E+W+Y$ for their total. The norm includes both angular degrees and both copies. The wall has tension $9/8$. The memory and reserve have zero pressure, while radiation has pressure $\rho/3$. On the positive density branch of the junction,
$$
 T=R^3\left(\sqrt{k^2+1+R^{-2}-m_R/R^4}-9/8\right).
$$
Let $J$ be the **net** inward flux per unit area on one face. With incident and reflected area-normalized characteristics $A,B$, define $I$ as the power entering the heating circuit after the reversible memory. For $D=A-\sqrt{2\gamma}X$, $\dot X=-\gamma X+\sqrt{2\gamma}A$, $B=\eta D$, one has
$$
 2R^3J=2(|A|^2-|B|^2)=\dot W+I,
 \qquad I=2(1-\eta^2)|D|^2\ge0.
$$
The reserve accepts a fraction $f$ of $I$ and releases energy at rate $hY$. Thus
$$
 \dot Y=fI-hY,\quad \dot E+kE=(1-f)I+hY,\quad
 \dot T=2R^3J-kE.
$$
The last equation also follows from the wall conservation law. In particular $I$ and $2R^3J$ need not agree.

Suppose $\rho=a q(R)$ for a measured shape $q$ with unknown positive normalization $a$. On each expanding interval with nonzero denominator the exact identity is
$$
 \boxed{a=\frac{\int_{\tau_1}^{\tau_2}2R^3J\,d\tau-[T(\tau_2)-T(\tau_1)]}
                   {\int_{R_1}^{R_2}R^2q(R)\,dR}} .
$$
Indeed $kE\,d\tau=R^2\rho\,dR$. This test uses the expansion work. Equal radius histories, mass endpoints, integrated net input and radiation shape force equal normalizations. This conclusion requires neither a specified decay rate nor constant routing. Different intervals must give the same $a$. Small work makes the ratio ill-conditioned. Without mass or flux data the formula need not identify anything. The pressure assumption matters since pressure in the hidden component would also contribute work.

## Exact feasibility for a proposed radiation history

Fix nonnegative locally integrable power $I$, a known bounded measurable decay rate $h\ge0$, an initial reserve $Y_0\ge0$ and a routing bound $0\le F\le1$. Allow $0\le f(\tau)\le F$. Take positive absolutely continuous $R$ and nonnegative absolutely continuous target $E$. Set
$$
 L=\dot E+kE,\qquad
 Y=Y_0+\int_{\tau_0}^{\tau}(I-L)\,dt.
$$
**Criterion.** The target is realizable in this heating circuit exactly when $Y\ge0$ and, almost everywhere,
$$
 (1-F)I+hY\ \le L\ \le I+hY.
$$
Necessity follows by summing the two energy equations and using the routing bound. For sufficiency choose $f=(I+hY-L)/I$ where $I>0$ and zero elsewhere. At zero input the bounds force $L=hY$. This constructs the required split using a prescribed target, current input and the accumulated reserve. There is no borrowing from later arrivals. If both $f$ and $h$ may vary with $0\le h\le H$, the limits instead become $(1-F)I\le L\le I+HY$. Store only when $I>L$, and release only when $L>I$, using $f=(I-L)/I$ or $h=(L-I)/Y$ respectively. The bounds ensure that the needed denominator is positive.

For a prescribed shape let $e=R^3q$, $\ell=\dot e+ke$, $Q=\int\ell\,d\tau$ and $U=Y_0+\int I\,d\tau$ with integrals starting at $\tau_0$. Then $E=ae$, $L=a\ell$ and $Y=U-aQ$. With fixed $h$, intersect the linear constraints
$$
 a>0,\qquad aQ\le U,\qquad
 (1-F)I+hU\le a(\ell+hQ)\le I+hU.
$$
This gives an interval of admissible scales, possibly empty or a singleton. If the initial radiation energy is fixed, impose $ae(\tau_0)=E_0$ too. With specified geometry and wave fields also require $E+Y+W=T$ pointwise. A feasible split for frozen inputs does not ensure that the prescribed geometry and input solve the coupled problem. A change of pressure can change both the radius and the returning field.

## Testing a constant material law without differentiating the data

If the histories and absolute normalization are known, recover $Y=T-W-E$. In each interval $j$ integrate $A_j=\int I\,d\tau$ and $B_j=\int Y\,d\tau$. Here the subscripted symbols denote integrals, distinct from the field characteristics. Constant $f,h$ require
$$
 \Delta_jY=f A_j-h B_j .
$$
Two intervals with $A_1B_2-A_2B_1\ne0$ determine at most one pair. Check its allowed range and predict the remaining intervals. Agreement on a finite number of bins is only a necessary test. Agreement on every interval implies the differential law almost everywhere. If $Y$ is proportional to $I$ throughout the data the parameters cannot generally be separated.

## Sharp example for the heating circuit alone

Take $x=1+\tau$ on $1\le x\le2$, $R=2x$, $I=2cx$ with $c>0$, both initial energies zero, $F=1/2$ and $h=1$. Specify the energy shape
$$
 e(x)=\frac{2(x^3-1)/3-(x^2-1)/2}{x},\qquad q=e/R^3 .
$$
Then $\ell=2x-1$, $Q=x^2-x$, $U=c(x^2-1)$. The lower bound is $a\ge c$. The upper bound is $a\le c[1+x/(x^2+x-1)]$, smallest at 2 because the derivative of the fraction is $-(x^2+1)/(x^2+x-1)^2$. Reserve positivity gives the weaker cap $3c/2$. The exact interval is $[c,7c/5]$. In contrast, if both $f,h$ are required to be **constant**, even with $h$ free, comparison of constant and quadratic terms in
$$
 2cx-a(2x-1)=2fcx-h[c(x^2-1)-a(x^2-x)]
$$
gives $a=hc$ and $h(c-a)=0$. Thus $a=c$, $h=1$, $f=1/2$. This example illustrates controller freedom at fixed input and expansion. It makes no claim of a self-consistent bulk solution or microscopic thermalization.

## Saturating a finite release cap

Take the fully routed case $f=1$ with constant $h>0$, and replace $hY$ in both balances by $\min(hY,\,b k g(R))$ for $b\ge0$, $k>0$, $g\ge0$. A clipped release belongs to the variable-rate class above, but the rate is now specified by the state. For a fixed expansion and input history define
$$
 G(R)=\int_{R_0}^R g(r)\frac{dr}{r},\qquad
 U=Y_0+\int_{\tau_0}^{\tau}I\,dt .
$$
**Exact threshold on a given trace.** Release follows the cap throughout the interval if and only if
$$
 U\ge b\left[G(R)+\frac{k g(R)}{h}\right]
$$
almost everywhere. To see this, integrate the reserve equation under the proposed release, giving $Y=U-bG$. The inequality is precisely $hY\ge b k g$. Conversely this candidate solves the clipped equation, which is Lipschitz in $Y$ and hence unique for given inputs. The sharp upper limit on $b$ is the essential infimum of $U/(G+kg/h)$ wherever the denominator is positive. If it vanishes everywhere the cap is zero for any $b$. Changing $b$ can change the self-gravitating trace, so this is a consistency criterion and not a parameter bound computed once for all trajectories.

For $g=(1-(2/R)^4)^4$ and $R_0=2$, put $z=1-(2/R)^4$. Then
$$
 G(R)=\frac14\left[-\log(1-z)-z-z^2/2-z^3/3-z^4/4\right].
$$
Near zero evaluate this as $\tfrac14\sum_{n=5}^\infty z^n/n$ to avoid cancellation. If the reserve starts empty, $k\to k_0>0$ and $I\sim c t^p$ in elapsed wall time $t$ with $c>0$, $p>-1$, then $U\sim c t^{p+1}/(p+1)$ and $G+kg/h\sim k_0(4k_0)^4 t^4/h$. For $p>3$ no positive cap coefficient can be sustained from onset. For $p<3$ every finite coefficient passes the local test sufficiently close to onset. At $p=3$ compare $c/4$ with $b k_0(4k_0)^4/h$. Equality requires higher orders.

Once release tracks the cap, $d(R^4\rho)/dR=b g(R)$. Thus a common launch radius and zero initial radiation give identical normalized radiation histories for any positive coefficients and any inputs that keep the cap active. For a common coefficient even the absolute radiation density agrees. This argument does not imply equality of expansion rates, reserve energies, charge transfers or incident waves.

## Where the radiation peaks

For full routing and continuous saturation from $R=2$ with empty initial radiation, set $y=2/R$. Then
$$
 \begin{aligned}
 R^4\rho &= b \mathcal F(R),\qquad \mathcal F(R)=\int_2^R g(r)\,dr
 = 2\sum_{j=0}^4(-1)^j\binom4j\frac{1-y^{4j-1}}{4j-1} .
 \end{aligned}
$$
Near launch use $\mathcal F=2(1-y)^5 P(y)/(1155y)$ with coefficients of $P$ in order of **increasing** power
$$
 (1155,3727,7085,9705,10710,9870,7602,4970,2695,1155,385,77).
$$
This factorization avoids subtracting large terms near the fifth-order zero. Also $R^3\rho=b \mathcal F/R$, the cumulative release is $bG$, and the work done by the radiation is $b(G-\mathcal F/R)$.

For $b>0$ the derivative of $\rho$ has the sign of $M=R g-4\mathcal F$. Since $M(2)=0$ and
$$
 M'=(1-y^4)^3(19y^4-3),
$$
$M$ first increases and then strictly decreases to $-\infty$. Its unique interior zero lies between 3.99598903 and 3.99598904 by rational evaluation. This is the unique density maximum if the saturated trajectory reaches and continues past it. At $b=0.16$, $\rho(4)\simeq0.00048373198406$. The peak radius is a consequence of the chosen release law. It cannot distinguish particular emitters obeying that law.
