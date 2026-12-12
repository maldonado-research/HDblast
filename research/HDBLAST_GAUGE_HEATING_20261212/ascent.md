# Too much damping prevents the first climb

A larger seed takes away more of the field's initial speed and increases the drag. For the specified post-cut equations one can exclude entire ranges of parameters without integrating the post-cut trajectory. In any row below, **both** lower bounds must hold, with $0<\delta<1$. Then the field reverses below the crest before time $0.1$, while the shell is still contracting and $a^2>2\mu$.

| Launch | Seed fraction $\delta$ at least | $K$ at least |
|---|---:|---:|
| 0 | 0.005 | 100,000 |
| 1 | 0.0055 | 100,000 |
| Either | 0.01 | 92,000 |
| Either | 0.0001 | 140,000 |

These are sufficient bounds. They leave the precise transition, subsequent attempts to climb, and the physical validity of the heating law open.

## What the calculation assumes

The [rational checks](ascent.py) apply to any cut with $4.69\le a_0\le4.70$, $9.42\le\mu_0\le9.46$ after projecting the mass at fixed $H$, $-0.014\le H_0\le-0.013$ and $0.00105\le\phi_0\le x_0$. The speed immediately before the debit lies in the indicated interval.

| Launch | $x_0$ | $u_-$ | $u_+$ |
|---|---:|---:|---:|
| 0 | 0.00105123 | 0.040000 | 0.040001 |
| 1 | 0.00105359 | 0.038857 | 0.038859 |

The rounded numerical cuts can be checked with `check_cut(tail, f)`. This does not enclose the error of the incoming simulation. The proof uses the model's cubic climb $V=A(\phi/D)^2(3-2\phi/D)$ with $D=0.0012$ and $A=0.01272$, and the stated power law with a constant $K$. The debit puts a fraction $\delta$ of the initial kinetic density in radiation. Denote $r^{1/4}$ by $w$. On a first ascent,

$$
\dot u=-V'-(3H+b^2+Kw^3)u,\qquad
\dot w=Ku^2/4-Hw.
$$

## A short time interval suffices

Work up to the first of reversal, $\phi=X=D-10^{-12}$ or time $0.1$. Assume temporarily $4.5<a\le 4.7$, $0<\mu<10$ and $-0.04<H<0$. Then $w$ increases, and in each row $Kw_0^3>0.12$ even at the lower seed and speed bounds. Thus $u$ decreases and $u<0.041$. Also $b^2<0.02$ throughout this field interval. The energy equation with $0\le e+p\le 2e$ and nonnegative loss gives

$$
e\le e_0(a_0/a)^6 \le (A+0.041^2/2)(4.7/4.5)^6<0.02.
$$

With these bounds the mass and acceleration equations give $0\le\dot\mu<0.05$ and $-0.2<\dot H\le 1/4.5^2$. Integrating for at most $0.1$ keeps $H,\mu$ strictly inside the assumed limits and $a\ge4.69(1-0.04/10)>4.5$. This closes the temporary bounds by continuity. In particular $a^2>2\mu$.

Now $y=D-\phi$ obeys $\ddot y\ge V'=6A\phi y/D^3\ge200^2 y$. Looking backwards from time $t$ while $\dot y\le0$, the positive kernel of the forced equation gives $y(0)\ge y(t)\cosh(200t)$. If the ascent lasted until $0.1$ with $y\ge10^{-12}$, we would have $y(0)\ge10^{-12}\cosh(20)>0.00015$, impossible. We only need to rule out arrival at $X$.

## Lower bound on the speed required to reach X

Suppose the field reaches $X$. It must first cross $x_0$. For $x_0\le x=\phi\le X$, put $E=V+u^2/2$. Then

$$
\frac{dw}{dx}\ge Ku/4,\qquad
-\frac{dE}{dx}\ge(Kw^3-0.12)u.
$$

Use the lower endpoints $K_*,\delta_*$ of the chosen row and any $s\le(\delta_*u_-^2/2)^{1/4}$ with $K_*s^3>0.12$. Given any lower speed function $0\le v(x)\le u(x)$, take

$$
I(x)=\int_{x_0}^x v(z)\,dz,\qquad
B(x)=(s+K_*I(x)/4)^4-0.12 I(x).
$$

Since $w\ge s+K_*I/4$, the energy cost per unit field distance is at least $B'(x)$. Integrating to $X$ supplies the next lower bound,

$$
u(x)\ge \sqrt{2[V(X)-V(x)+B(X)-B(x)]}.
$$

Start with $v=0$. Divide the interval into 256 equal cells and use the bound at each cell's right endpoint over that whole cell. This is conservative because $u$ decreases. The code integrates the resulting constant pieces exactly, rounding the seed root and each speed **down** to multiples of $10^{-12}$ via integer square roots. It tests the squared bound at $x_0$ against $(1-\delta_*)u_+^2$ with rational arithmetic. Within nine iterations every row demands more speed than was available even at the cut. This contradiction rules out arrival at $X$, so reversal comes first. At zero speed $\dot u=-V'<0$, proving a crossing.

A larger $K$ or $\delta$ only strengthens the inequalities used here. No ordering of whole numerical trajectories or their eventual outcomes is assumed. Run `python -I -B ascent.py` to repeat the six comparisons and short-time bounds.
