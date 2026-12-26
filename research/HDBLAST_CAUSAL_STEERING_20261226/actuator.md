# Charging the cost of steering

[Study](README.md) · [Source and local entropy allowance](source.md) · [Checks](actuator.py) · [Earlier thermal ports](../HDBLAST_THERMAL_BANDS_20261226/modes.md)

Can the source pay for a dissipative steering coordinate without drawing extra energy from outside? Here is one **conditional thermodynamic budget**. It allocates potential energy inside the prescribed source store and charges the irreversible heat against the local entropy allowance. It assumes an ideal converter, controllable stresses and a particular drag law. It gives no microscopic design for the angular and frequency selector.

## Account for each transfer once

Use emitter proper time $s$ and the same units per proper area as the source. Let $m=\delta h(s)$ be the command and $a$ the actual inner-edge control coordinate before the small angular offset. Take $0\le\delta\le0.005$, stiffness $k=0.4$, drag coefficient $k\tau$ and negligible inertia. The command applies generalized force $km$. The restoring force is $-ka$, so
$$
 \tau a'+a=m,\qquad
 E=\tfrac12 ka^2,\quad P=km a',\quad D=k\tau(a')^2,\qquad E'=P-D .
$$
$P$ is signed mechanical power, allowing recovery when negative. $D$ is irreversible heat deposited in the thermal material. This model drives the coordinate by a force and keeps the potential centered at zero. Moving the potential minimum would require a different work convention.

Within the store $V$ fixed by the junction, dedicate a constant reserve $R_c=5\times10^{-6}$ to steering. Its two parts are the coordinate energy $E$ and a battery $R_c-E$. Assign pressure minus energy density to both parts and to the remaining store $V-R_c$. This is an explicit constitutive assumption that keeps $p_e=U-V$. It could fail for a physical device with inertia, additional stresses or recoil. Assume negligible entropy in the stored work and reversible capacity to return mechanical work to the battery.

Supply work $D$ per unit time to the battery, so $(R_c-E)'=D-P$. The remaining store needs net power $V'$. Thus the converter must supply net work $L=V'+D$. When $L<0$ the store is discharging overall into the material. The balances read
$$
 U'=-J-L+D=-J-V',\qquad (U+V)'=-J .
$$
The material receives the dissipated heat. Its gross removal of entropy must now cover the extra entropy production $D/T$. The local port allowance $j_{\rm loc}$ must satisfy
$$
 S'\ge -j_{\rm loc}+D/T,\qquad
 V'+D\le T j_{\rm loc}-J .
$$
This is stronger than checking $V'$ alone. Subtracting $D$ again from the escaping flux would count the same energy twice. A fixed reserve does not imply that the full store $V$ returns to its initial value.

## Bounds through emitter age 0.80

Use the [source bounds](source.md) with up to 12% uniformly unavailable spectral capacity. Write $d=1-C$ for the mean cosine deficit. Since $0.064<\Sigma<0.203$ and $g>2.55$, concavity gives $J_0=\Sigma(g-8\Sigma)>0.13$ by checking the endpoints. Also $b<2.06$ and $800(\Sigma/\Sigma_{\rm ref})^{5/2}<4400$. Thus the width scale $f>1.01(0.13)/4400$. The angular map has $q(u)\ge fu$ for $0\le u\le1$, so
$$
 d\ge\tfrac12\int_0^1 (fu)^{2/3}\,du=0.3 f^{2/3},\qquad
 V=\frac{eJ_0}{6b}(1-wC)\ge\frac{eJ_0}{6b}d>5.4\times10^{-6}.
$$
The positive causal average gives $0\le a\le\delta$, hence $E\le R_c<V$. The whole allocation is nonnegative.

Before steering, $D=0$. During and after steering, $J=J_0$ and the derivative of the response is an average of the command derivative. Therefore
$$
 |a'|\le\|m'\|_\infty<0.165,\qquad
 \tau |a'|=|m-a|\le0.005,\qquad
 D/J<0.00254 .
$$
From age 0.52 to 0.80 the source bounds give $|V'|/J<0.036$ and $Tj_{\rm loc}/J-1>0.236$. Thus even with drag the required work fits the allowance. At $\tau=0$ use the reversible algebraic limit $a=m$, $D=0$. The illustrative stiffness is a free parameter. An actual selector might require much more work.

## Net work and the tail

The command ends at $s_c=0.697$. For $\tau>0$ the coordinate then decays exponentially. The residual energy is $E(s_c)\exp[-2(s-s_c)/\tau]$. It must be retained when accounting for the cost over a finite window. Only under continued relaxation and recharge does the dedicated battery return asymptotically to its original state. This extrapolation concerns the isolated response law, with no assertion of sustained emission after the tested interval.

Writing $W=\int_0^{s_c}P\,ds$, one obtains
$$
 W=E(s_c)+\int_0^{s_c}D\,ds=k\tau\int_0^\infty (a')^2\,ds .
$$
For nonzero $\tau$ and $\delta$, a convenient upper bound is
$$
 0<\frac{W}{k\delta^2}\le
 \min\left\{1,
 \frac{5\pi^2\tau}{16}\left(\frac1{0.16}+\frac1{0.124}\right),
 \frac{0.035+35(0.16+0.124)/256}{\tau}\right\}.
$$
For the first term integrate $m a'$ by parts and retain only the falling command with $a\le\delta$. For the second use $\int(m')^2=\int(a')^2+\tau^2\int(a'')^2$, and for the third use $\int m^2=\int a^2+\tau^2\int(a')^2$. All cross terms vanish on the complete trajectory. Integrating the two sine-fourth ramps gives the stated constants.

| Response time | $W/(k\delta^2)$ | $E(s_c)/(k\delta^2)$ | Net work at $\delta=0.004$ |
|---:|---:|---:|---:|
| 0.005 | 0.206411 | 0.000011 | 1.3210 × 10⁻⁶ |
| 0.020 | 0.532693 | 0.013868 | 3.4092 × 10⁻⁶ |
| 0.040 | 0.599685 | 0.061327 | 3.8380 × 10⁻⁶ |
| 0.080 | 0.502170 | 0.085867 | 3.2139 × 10⁻⁶ |

Run **python3 -IB actuator.py**. The script checks the budget inequalities using rational arithmetic. For the table it uses the analytic harmonic response on each ramp, adds the decaying homogeneous solution for continuity, and integrates the work and drag separately by Simpson quadrature at two resolutions. The table is numerical. A complete device model still needs the work and entropy of spectral modulation, the control clock, fluctuations, thermal relaxation and all unmodeled internal losses.
