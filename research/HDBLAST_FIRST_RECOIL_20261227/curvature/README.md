# First recoil on a curved exterior

[Study](../README.md) · [Force argument](../force.md) · [Characteristic solver](check.py)

**The first nonuniform harmonic still pushes too hard.** With an exactly linear velocity ramp, the early normal impulse exceeds the emitted energy for harmonic indices 1 and 2. The sign flips at 3. A mixture that cancels the quadratic effect still has a small excess impulse at cubic order in this test.

## Independent evolution

Freeze the initial exterior metric, set $e=1.8$, $f(r)=1+r^2-8/r^2$ and $B=\sqrt{f(e)}$. In proper time $t$ at the shell use the radial coordinate $x$ with $r(0)=e$ and $r_x=f/B$. The radial metric is $f(-dt^2+dx^2)/B^2$. This is a test field on a static vacuum geometry. It omits the gravitational response to the pulse and the motion or stresses needed to implement its boundary drive.

For each harmonic of degree $n-1$, put $\lambda=n^2-1$, $\mu^2=\lambda/e^2$. Starting empty, prescribe $\psi(t,0)=t^2/2$ for $t>0$. Evolve the original massless equation

$$
 \psi_{tt}-\psi_{xx}=Q,\qquad Q=\frac{3r_x}r\psi_x-\frac{f\lambda}{B^2 r^2}\psi .
$$

Use $u=t-x$, $w=t+x$, $L=\psi_t+\psi_x$, $R=\psi_t-\psi_x$. The code integrates $2L_u=2R_w=Q$ and $2\psi_w=L$ by trapezoidal steps in the triangle $0\le u\le w$, $u+w\le 2T$. Data vanish at $u=0$. At $u=w$ impose $R+L=2t$ and solve for $L$ using its incoming characteristic. Neither the anticipated curvature coefficient nor an exterior impedance is imposed. On the shell $v=t$, $F=-\psi_x=v-L$. Use Simpson integration for energy $E=\int vF\,dt$ and the difference from normal impulse $E-I=\tfrac12\int(\mu^2\psi^2-L^2)\,dt$. For mixtures sum each integral with weights proportional to squared launch slopes before taking ratios.

## A check one order further

For a separate prediction, set $Y=r^{3/2}\psi$. Its equation has the form $Y_{tt}-Y_{xx}=-U(x)Y$. Write

$$
 C=\frac{3B}{2e},\qquad U(0)=\mu^2+\frac{3f'(e)}{2e}+\frac{3B^2}{4e^2}.
$$

Integrate $2\partial_u(Y_t+Y_x)=-UY$ at $w=T$. In this triangle the freely outgoing term $e^{3/2}u^2/2$ has an $O(T^4)$ field correction by two characteristic integrations with bounded potential. Replacing $U$ by $U(0)$ costs $O(T^4)$ in the first derivative. Thus $(F-v)/\psi=C+U(0)T/6+O(T^2)$ at the shell. Substitution gives, for normalized weights,

$$
 \frac{1-I/E}{T^2}=g-T\left(\frac{C\langle U(0)\rangle}{48}+\frac{3Cg}{8}\right)+O(T^2),
 \qquad g=\frac{3}{40}(\langle\mu^2\rangle-C^2).
$$

For the tuned pair put weight $C^2/\mu_3^2=0.49805555\ldots$ at $n=3$ and the rest at $n=1$. Then $g=0$. The predicted cubic coefficient of $1-I/E$ is $-0.16001032$. At $T=0.08/2048$ the numerical cubic ratio is $-0.16001290$. This next term assumes the stated ramp and frozen geometry.

| Index or weights at 1, 2, 3 | Scaled deficit at $T=0.08$ | At $T=0.005$ | Predicted limit $g$ |
|---|---:|---:|---:|
| 1 | −0.099925 | −0.092700 | −0.092233 |
| 2 | −0.034639 | −0.023507 | −0.022788 |
| 3 | +0.074050 | +0.091813 | +0.092953 |
| 2, 3, 5 | +0.006671 | +0.020315 | +0.021193 |
| Tuned pair | −0.013242 | −0.000802 | 0 |

Run **python3 -IB check.py** with NumPy and SciPy. At fixed $T=0.08$ doubling the 64, 128, 256 and 512 step counts gives maximum changes of $5.00$, $1.25$ and $0.313$ in millionths across both ratios. Using 512 steps and the last two of 12 shrinking durations, linear extrapolation differs by less than $2\times10^{-9}$ from $C=1.10894851\ldots$ and the five predicted limits here. A separate extrapolation in mesh and duration checks the slopes. In a constant-radius control, the 512-step wall response agrees within $7\times10^{-8}$ in $(F-v)/\psi$ with convolution of $\psi$ against $\mu J_1(\mu t)/t$. These are numerical checks for fixed low harmonics. They provide no uniform estimate over arbitrarily large $n$.
