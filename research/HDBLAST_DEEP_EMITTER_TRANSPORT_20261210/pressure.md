# A contracting receiver with general isotropic pressure

The receiver cannot turn from contraction to expansion in the regular exterior of this benchmark even if its material pressure differs from the radiation value. This result applies to isotropic matter satisfying the null energy condition, $e+p\ge0$, with positive total density including the tension, $1+e>0$. In particular it allows dust ($p=0$) and negative pressure down to $p=-e$. The radiation-specific energy-transfer ceiling has its own assumptions. [Radiation bound](proof.md) · [Gravitational model and units](finite/README.md)

## The two faces and the receiver’s clock

Write $H=(da/d\tau)/a$ on the receiver. Its normalized density and pressure above tension are $e$ and $p$. Each copy of the source radiates nonnegative local power $P$ per unit solid angle on its own clock $s$. The two radial beams arrive with frequency ratio $g=ds/d\tau=B_s/B_w$, with $B_w=a(1+e+H)$. The total incoming power per unit proper receiver volume is $F=2Pg^2/a^3$. Each bulk has its own identical mass parameter $\mu$, measured on the same ray. In each bulk $d\mu/ds=-4P B_s$, so on the receiver

$$
\dot\mu=-4P B_s g=-2F a^4(1+e+H),\qquad
\dot e=-3H(e+p)+F .
$$

Dots denote receiver proper-time derivatives. The first equation accounts for a single gap while the second accounts for the flux from both faces. The receiving wall absorbs the incident energy. These relations use a radial null flux, equal reflected bulks, a pressureless radiating source, and the same tuned tension, curvature and initial conditions as the finite-pulse calculation.

## A pressure-independent bound on the expansion rate

The angular junction gives $H^2=2e+e^2+\mu/a^4-a^{-2}$. Differentiate on the initially contracting branch, substitute both conservation equations, and cancel the common factor $2H$. The result is

$$
\dot H=a^{-2}-3(1+e)(e+p)-2\mu/a^4-F .
$$

The source mass inequality gives $\mu\ge m=4-2E_0B_{s0}=3.17311250\ldots$ for every regular exterior cut at or after first light, independently of the pressure at the receiver. With $F\ge0$ and $e+p\ge0$, it follows that $\dot H\le(a^2-2m)/a^4$. At first light the wall is already contracting, with $a_1=1.78017652\ldots$ and $H_1=-0.28765170\ldots$. While it continues contracting it obeys $a\le a_1$ and $a_1^2=3.16902844\ldots<2m$. The comparison function $(a^2-2m)/a^4$ increases with $a$ in this range. Hence

$$
\dot H\le\frac{a_1^2-2m}{a_1^4}=-0.3163674615\ldots,qquad
H(\tau)\le H_1-0.31636746\,(\tau-\tau_1).
$$

A first turnaround would require $H$ to reach zero from below. The inequality on the preceding open contracting interval excludes that possibility by continuity. It also covers the limit of vanishing incident flux after the pulse. The proof ends at the first loss of the common untrapped exterior, timelike shell matter or distinct surfaces. A different launch or bulk mass requires checking $a_1^2<2m$ again. [Source mass inequality](finite/README.md) · [First light and constants](native/results.json)

The quantity bounded here is $\dot H$. The acceleration of the radius obeys $\ddot a/a=\dot H+H^2$ and requires its own sign check. The radiative equation of state $p=e/3$ gives the stronger explicit result $\ddot a/a=-\mu/a^4-2e-3e^2-F<0$ in this benchmark. The verifier checks the general-pressure identity against a finite difference of the junction constraint at multiple simulated cuts using $p=-e$, $p=0$, $p=e/3$ and $p=e$, both with and without incident flux. These checks change the instantaneous pressure at fixed states. The analytic argument supplies the result for continuous histories. [Reproduction code](verify.py)
