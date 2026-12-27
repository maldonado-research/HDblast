# How much energy does a coherent return line hold?

[Reproduce](check.py) · [Thermal spectrum](../../HDBLAST_THERMAL_RESONANCE_20261227/bank.md) · [Pressure and supply](../../HDBLAST_THERMAL_RESONANCE_20261227/force.md)

**A long return line fails even with perfect frequency-by-frequency matching.** If every reflected wave travels at least $8.17\times10^{-6}$ before reaching the mixer, the stored energy required for the target output exceeds the assumed launch allowance. At the other extreme, one fixed mixer with a delay up to $4\times10^{-10}$ transmits over 80.9% of the available thermal power while storing little energy. These statements concern a stationary source with continuous coherent feedback. Times are measured on the source clock in units with light speed and the anti-de Sitter radius equal to one.

## What circulates

Use one resonator per direction and class at the earlier constant rotation $m=1$. Fix its center $\Omega$ across all carriers in that class. Its lifetime $T$ is 0.00016 for fast and 0.00032 for slow. For angular frequency $\omega$, set

$$
v=2T(\omega-\Omega),\quad H=(1+iv)^{-1},\quad
c=\frac{11}{5\sqrt5},\quad d=\frac{2}{5\sqrt5}.
$$

The outgoing and reflected amplitudes per unit incident amplitude are
$$
t=-d(1+4H),\qquad r=c(1-0.4H)-0.8dH.
$$

Let $w$ be the fresh amplitude and $x$ the incident amplitude including returns. A dispersionless line carries **all** of $rx$ to the mixer after time $\Delta$. The mixer has real feedback amplitude $0\le\rho<1$, fresh coupling $k=\sqrt{1-\rho^2}$ and phase factor $z=\exp[i(\phi-\omega\Delta)]$. The unused port leaves the feedback system.

$$
x=kw+\rho zrx,\qquad y=tx,\qquad b w=k zrx-\rho w.
$$

Since $|r|^2+|t|^2=1$ and $|r|\le c<1$, the geometric sum converges. Thus

$$
G=\frac{|y|^2}{|w|^2}=\frac{(1-\rho^2)|t|^2}{|1-\rho zr|^2},\qquad
b=\frac{zr-\rho}{1-\rho zr},\qquad G+|b|^2=1.
$$

Only $|w|^2$ counts toward fresh input. The internal resonator state is $2Hx/\sqrt5$. In steady operation each carrier stores

$$
B=0.8T|Hx|^2+\Delta |rx|^2
=\left(30.25\Delta+\frac{25T-750\Delta}{25+v^2}\right)|y|^2.
$$

This follows from $|t|^2=0.032(25+v^2)/(1+v^2)$. Far from resonance each unit of outgoing power requires nearly 30.25 units of power in the return line. Splitting the return before the flight or adding another output changes the accounting.

## A bound independent of the choice of center

Use the retained thermal power weights $p_n$ from the [thermal calculation](../../HDBLAST_THERMAL_RESONANCE_20261227/bank.md). In each class and direction, $\sum p_n=1$ and $p_n\le gh$ with

$$
g=5/11.5,\qquad h=(1.8\Theta q^{1/3})^{-1},\qquad
q\ge10^{-8},\qquad 680000\le\Theta\le1410000.
$$

Here $h<0.0005$. The allowed bands run from 136000 or 680000 up to 22560000. The dimensionless frequency spacing is at least $h$ in $\omega/\Theta$. The probability that $|v|\le s$ is at most $gh+gs/(T\Theta)$. Integrating against $2s/(a^2+s^2)^2$ for $s\ge0$ gives, for every $a>0$,

$$
M_a=\sum_n \frac{p_n}{a^2+v_n^2}\le
g\left(\frac{h}{a^2}+\frac{\pi}{2aT\Theta}\right),\qquad
M_5<0.001265.
$$

Let $W$ be total available fresh power and $Y$ the total outgoing power. Each carrier can emit at most its available fresh power, even with separately tuned mixers. For a common lower bound $L$ on the line delays, reduce the line energy to $L|rx|^2$ while keeping the actual fields. Sum the resulting inequality over directions and classes. With target $Y=J$ and the earlier supply assumption $W\le1.264J$,

$$
\frac{B}{J}\ge 30.25L-1.264(0.001265)\max(0,750L-0.004).
$$

Both slopes are positive. At $L=8.17\times10^{-6}$ the lower bound exceeds 0.0002437. At $10^{-5}$ it exceeds 0.0002969, and at $\pi/80000$ it exceeds 0.001147. Each contradicts the earlier $B/J<0.0002435$ **if** the same pressure allowance applies to the combined store. This imports an assumed stress law for the flight energy. A supported guide with different stresses needs its own junction calculation. The argument assumes no extra inputs, redistribution, frequency conversion or transient release.

## A short line that passes both stationary tests

Take $\rho=c$ and $\phi=11348000\Delta$ for every direction and branch. At zero delay $z=1$ and

$$
G_0=\frac{25+v^2}{17.5^2+v^2},\qquad
\sum p_n|b(1)|^2=281.25 M_{17.5}<0.3181^2.
$$

For nonzero delay the map from $zr$ to $b(z)$ preserves the disk distance $D(f,g)=|f-g|/|1-\bar f g|$, by direct substitution. Therefore

$$
D(b(z),b(1))=\frac{|r||z-1|}{|1-|r|^2 z|}
\le\frac{c}{1-c^2}|z-1|\le 30.75(11212000)\Delta=u.
$$

The phase uses the midpoint of the widest band. When $u<1$, the greatest modulus within disk distance $u$ of a point of modulus $s$ is $(s+u)/(1+su)$. This follows by minimizing distance at fixed moduli, which aligns the two phases. The function $F(a)=((\sqrt a+u)/(1+u\sqrt a))^2$ is increasing and concave for $0\le a\le1$. Indeed its derivative at $a=s^2>0$ is $(1-u^2)(1+u/s)/(1+us)^3$, decreasing with $s$.

For full thermal input, Jensen's inequality gives $Y/W\ge 1-F(0.3181^2)>0.809$ through $\Delta=4\times10^{-10}$. For $\Theta\ge1350000$ one can use $h<0.000192$ and replace 0.3181 by 0.22564. This gives $Y/W>0.9158$ through $\Delta=2\times10^{-10}$. In both cases,

$$
\frac{B}{Y}\le30.25\Delta+\frac{0.008 M_5^{\rm max}}{Y/W}
<0.0000128,\qquad M_5^{\rm max}=0.001265.
$$

The efficiency exceeds $1/1.264$. This is a test of the ratio required by an aggregate upper limit on supply. It does not establish that enough power is available at each angle. Short feedback changes the effective broadband transmission seen by the fresh input. The 3.2% direct power of one isolated encounter cannot be imposed unchanged on the entire sum of returns.

## Finite-mode checks

Take $q=1.1\times10^{-8}$, $\Theta=1350000$, lower cutoff 680000 and $\omega_n=\sqrt{n^2-1}/(1.8q^{1/3})$ for $n\ge2$. Weight by $(n\omega_n)^2/(\exp(\omega_n/\Theta)-1)$. Even and odd values of $\lfloor\omega_n/80000\rfloor$ give 43,711 fast and 43,878 slow carriers respectively. The centers are 5320000 and 5400000. The first three rows use the same mixer in both branches. The last two use separate trial settings in [the script](check.py).

| Delay | Mixer | Fast $Y/W$ | Slow $Y/W$ | Fast $B/Y$ | Slow $B/Y$ |
|---:|---|---:|---:|---:|---:|
| 0 | $\rho=c$, zero phase | 0.97458 | 0.98415 | 3.71e−7 | 4.58e−7 |
| 4e−10 | $\rho=c$, midpoint phase | 0.97099 | 0.98005 | 3.85e−7 | 4.73e−7 |
| 5e−9 | $\rho=0.98$, $\phi=0.03125$ | 0.86084 | 0.86462 | 6.31e−7 | 7.47e−7 |
| 1e−5 | Branch trials | 0.03759 | 0.03535 | 2.83e−4 | 3.04e−4 |
| $\pi/80000$ | Branch trials | 0.05991 | 0.05824 | 1.114e−3 | 1.151e−3 |

To check whether different settings could reverse the low transmissions, divide the phase circle into cells. In each cell let $\alpha$ be the smallest angular distance of $zr$ from the positive real axis, clipped above at $\pi/2$. Write $s=|r|$. Maximizing $G$ over $\rho$ separately for every carrier gives the upper bound

$$
G\le \frac{2}{1+\sqrt{1+[2s\sin\alpha/(1-s^2)]^2}}.
$$

For the derivation put $\rho=\tanh a$ with $a\ge0$. Minimize $(1+s^2)\cosh(2a)-2s\cos(\arg(zr))\sinh(2a)$ in the denominator. A negative cosine puts the minimum at $a=0$. Sum the bounds in a cell with weights $p_n$, then take the largest cell sum. This grants different maximizing phases within each cell, hence can overestimate what a common phase achieves.

| Delay | Fast upper, 64 cells | Fast upper, 256 cells | Slow upper, 64 cells | Slow upper, 256 cells |
|---:|---:|---:|---:|---:|
| 3e−8 | 0.729 | 0.562 | 0.730 | 0.561 |
| 1e−5 | 0.090 | 0.077 | 0.088 | 0.075 |
| $\pi/80000$ | 0.128 | 0.105 | 0.126 | 0.104 |

These numerical upper estimates round up from floating-point evaluations without interval arithmetic. They apply only to the specified direction, temperature, centers and delays. The trial settings have no optimality claim. Across the ten trials the maximum carrier energy residual was below $10^{-13}$. Independently summing the fields over 512 and then 1024 encounters gave maximum relative amplitude errors below $6\times10^{-8}$ and $2\times10^{-14}$, respectively. This checks convergence for steady sinusoidal inputs. It does not evolve a changing launch from empty, pay for the unused port, test mechanical support, or establish a thermal plasma.

Run **python3 -IB check.py --bounds** for rational checks of the analytical inequalities using the Python standard library. Run **python3 -IB check.py** with NumPy to include all finite-mode checks.
