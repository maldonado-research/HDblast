# Independent integration on outgoing light rays

The source and receiver evolve along the same outgoing light rays. This implementation uses the outgoing null coordinate $u$ to label each ray and reconstructs both the gap mass and the receiving density algebraically. At 80% storage in a vacuum-like component, the source at radius 1.9979 emits its prescribed pulse, recoils inward and stays distinct from the receiving wall. The shell reverses its contraction at radius **1.86712222** on its proper clock **1.26569343**. The shell still contains a positive radiation density of **0.02930554**. Local density uses critical-tension units and lengths and clocks use the AdS scale. [All cases and errors](results.json) · [Reproduction code](check.py)

## Source and receiver equations

The source starts with radial proper speed 3. Define $E$ as its proper energy per unit solid angle, $R$ as its radius, $s$ as its proper time and $P=-dE/ds$ as its prescribed luminosity per emitting face. With $A=\sqrt{1+R^2}$, write its inner-root rapidity as $v=A\sinh\alpha$, $\beta_i=A\cosh\alpha$. The finite variable $\chi=\alpha-\ln(E/E_0)$ removes the explicit power from the recoil equation. The source obeys

$$
B_s=Ae^\alpha-2E/R^2,qquad
\mu=4E(\beta_i-E/R^2),\qquad
\frac{ds}{du}=B_s,\qquad
\frac{dR}{ds}=v,\qquad
\frac{d\chi}{ds}=-\frac{R\beta_i}{1+R^2}-\frac{2E}{R^3}.
$$

For the wall, $w=1+e+H$ and $B_w=aw=d\tau/du$. Substituting $H=w-1-e$ into the Friedmann equation determines the density at each cut,

$$
e=\frac{(w-1)^2+a^{-2}-\mu a^{-4}}{2w}.
$$

Let $V$ be the stored vacuum-like density, $e-V$ the captured radiation density, and $\eta$ the fraction assigned to the former. With $g=B_s/B_w$, the total flux from both faces is $F=2Pg^2/a^3$. Then

$$
\frac{da}{d\tau}=aH,\qquad
\frac{dw}{d\tau}=a^{-2}-2\mu/a^4-4w(e-V),\qquad
\frac{dV}{d\tau}=\eta F .
$$

During reception we separately integrate $d\mu_{\rm lost}/du=4P B_s^2$ and $d[a^4(e-V)]/d\tau=(1-\eta)a^4F$ and compare them to the junction and stored-fluid reconstruction. The absolute errors through the pulse stay below $2\times10^{-10}$. The leading ray and the tail for the 80% case arrive at 0.0010512422 and 0.0012737468 on the wall clock. The minimum separation sampled during reception is 0.0018279, in areal-radius units on a common null cut. This radial coordinate difference is a check of ordering.

## Independent turnaround and release checks

After the pulse $V$, $C=a^4(e-V)$ and $\mu$ are constant until release. For $y=a^2$,

$$
\dot a^2=G(y)=V(2+V)y+[\mu+2C(1+V)]/y+C^2/y^3-1 .
$$

For $V>0$ the minimum on positive radii occurs at $y^2=[B+\sqrt{B^2+12 A C^2}]/(2A)$, where $A=V(2+V)$ and $B=\mu+2C(1+V)$. We test whether the outer simple root is reached on the contracting branch and check the exterior explicitly. The detector independently integrates the cut-clock motion through $H=0$ and computes the proper time by quadrature of $1/\sqrt{G}$. For the 80% case the two times agree within $7\times10^{-11}$. The source radius on the turnaround’s outgoing cut is 1.10173242 and its exterior lapse is positive. The vacuum-only case and the 75% case also turn, while 0% and 70% have no such root. Bisection with inverse polynomial interpolation gives a critical fraction of **0.74478386176** in the tested bracket. A double root at the exact threshold requires separate asymptotic interpretation.

Replacing the finite pulse by its zero-width limit predicts the recoil and received energy. At fixed remaining fraction $x$ one has $\alpha_{\rm final}=\alpha_0+\ln x$, $\Delta\mu=2E_0 B_{s0}(1-x^2)$ and $\Delta e=\Delta\mu/[2a_1^4(1+H_1)]$. The $H$ increment equals $-\Delta e$ during that instantaneous jump. Seven tabulated endpoint quantities approach these values in progressively shorter pulses. [Convergence records](results.json)

For 80% storage we also checked the specified internal conversion into radiation independently. The receiver reaches radius 2 again while expanding at time 2.53030554. A prescribed smooth conversion over the next 0.05 proper time transfers the stored component to radiation. This calculation integrates just the expanding Friedmann root and the comoving radiation gain $dC=-a^4dV$. With $V=0$ at the end, the closed shell reaches a maximum radius of **2.05302868** at time **2.97579346**. Both this maximum and its time follow from the resulting radiation-only Friedmann equation. The material during that final interval is radiation by construction. A temperature, particle distribution or observational match would require additional physics.

Run `python -I -B check.py --output /tmp/independent-motion.json` in this directory. To compare the distinct solutions, supply `--primary` followed by the output path of the primary finite-pulse solver. The comparison checks 22 fields or event diagnostics across the cases, including all five pulse tails, all three upward crossings of zero, all three outward returns, the prescribed release and the expansion maximum.
