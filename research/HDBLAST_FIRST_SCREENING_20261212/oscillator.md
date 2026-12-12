# Why does the electric field stop growing near 0.032?

A simplified calculation gives a first peak between **0.031897136 and 0.031897138** times the reference electric field $E_0$ when the scalar speed is fixed at $u=0.156$. The peak is close to the two fresh launches. The choice of speed was informed by those runs. This comparison isolates the competition between the drive and the growing current. The strict bounds apply to the simplified equations only.

## Fixed drive and immediate acceleration

Freeze the radius at 4.7 and the scalar speed at $u$. Set $s=\lambda(t-t_{\rm start})$, $\lambda=\Omega_0 L=452540941.06380904$, $B=5201356182.053545$, $\mu=0.000511\,{\rm GeV}/\Omega_0=0.28611890789888017$ and $q=0.303$. Use the recorded decimals as inputs. Let $x$ be the magnetic amplitude, $y=E/E_0$ and $N$ the scaled pair count. Assume unit longitudinal speed immediately after birth, ignore the energy cost at birth, and retain the mass only in the prescribed production rate. These shortcuts do not describe the initial motion of massive particles. Use primes for $s$ derivatives. Up to the first return to zero,

$$
c=\frac{3}{4.7\lambda},\quad g=\frac{Bu-3/4.7}{\lambda},\quad
x'=cy,\quad y'=gx-2N,\quad
N'=R(y)=h\frac{q^2}{4\pi^3}y^2 e^{-d/y},\quad d=\pi\mu^2.
$$

Set $R(0)=0$, $x_i=\sqrt{10^{-35}}$, $y_i=N_i=0$. Both members of each pair contribute to the current. The multiplier $h>0$ rescales the source, with $h=1$ the nominal choice. The wave energy changes at rate $(g+c)xy-2Ny$. In this approximation only acceleration draws energy from the wave.

## Unique first maximum

Write $w=\sqrt{cg}$ and $v_i=gx_i>0$. Differentiation and a first integral give

$$
y''=w^2y-2R(y),\qquad
(y')^2=F(y)=v_i^2+w^2y^2-\frac{h q^2}{\pi^3}y^3 I(d/y),\qquad
I(r)=\int_0^1 t^2 e^{-r/t}\,dt .
$$

For $y>0$, $F(y)/y^2$ decreases strictly from positive infinity to negative infinity. The drive term $v_i^2/y^2+w^2$ decreases and $y I(d/y)$ increases with positive derivative. The unique positive root $p$ is simple, so the solution reaches it in finite time with $y''=F'(p)/2<0$. The accumulated current has caught up with the driving term at $2N=gx$. The production rate is still positive at the peak.

| Fixed $u$ | Strict lower bound on $p$ | Strict upper bound on $p$ |
|---:|---:|---:|
| 0.120 | 0.031060821 | 0.031060823 |
| 0.130 | 0.031311637 | 0.031311639 |
| 0.150 | 0.031769486 | 0.031769488 |
| 0.155 | 0.031876141 | 0.031876143 |
| 0.156 | 0.031897136 | 0.031897138 |
| 0.157 | 0.031918022 | 0.031918024 |
| 0.160 | 0.031980040 | 0.031980042 |

Increasing $u$ raises $p$ since both drive terms increase. Increasing $h$ lowers it. At $u=0.156$, halving the source gives $p\simeq0.034320$, doubling it gives $p\simeq0.029772$, and even multiplying by 0.001 gives $p\simeq0.090990$. The multiplier for $p=0.1$ lies strictly between **0.000674587 and 0.000674588**. This is a comparison at fixed mass, charge, seed and drive. It gives no production threshold in the full shell calculation.

## Symmetry and the first electric zero

Uniqueness for the autonomous second-order equation implies $y(s_p+\Delta)=y(s_p-\Delta)$ about the peak time $s_p$. The first return to zero occurs at $2s_p$ with slope $-v_i$. The field therefore changes sign under a smooth continuation, although this model does not specify the subsequent motion of the charges. Neither $x$ nor $N$ retraces its path. Both increase during the positive lobe.

For a timing check set $m=1+d/p$. At $z=y/p\in(0,1]$, the inequality $1/z-1\ge-\log z$ gives $I(d/y)\le z^{d/p}I(d/p)$. Substitution at the root yields

$$
(v_i^2+w^2y^2)(1-z^m)\le F(y)\le v_i^2+w^2y^2 .
$$

Integrate $1/\sqrt{F(y)}$ from zero to $p$. In the upper error term bound $1/\sqrt{v_i^2+w^2 y^2}$ by $1/(wy)$. The remaining integral $\int_0^1 [(1-z^m)^{-1/2}-1]\,dz/z=2\log(2)/m$ gives

$$
\operatorname{asinh}(wp/v_i)<w s_p<
\operatorname{asinh}(wp/v_i)+2\log(2)/m .
$$

For $u=0.156,\ h=1$, **$538107<s_p<541196$**. The return slope has magnitude only about $5.7\times10^{-18}$. Changes in the drive can matter much more near the return than near the peak. For instance, a changing $g$ adds $g'x$ to $y''$. Finite acceleration and the energy of newly created particles also change the equation.

## Independent quadrature check

Run `python -I -B oscillator.py` to check [the brackets](oscillator.json) with standard Python. The [script](oscillator.py) tests both edges in the decreasing function $h(p)=\pi^3(w^2+v_i^2/p^2)/(q^2pI(d/p))$. It does not integrate a trajectory. For composite Simpson quadrature on 2,048 equal subintervals, the fourth derivative of the integrand is $X^5(X-4)e^{-X}/r^2$ with $X=r/t$. At $t=0$ all derivatives vanish by continuity. Its magnitude is at most $(6!+4\cdot5!)/r^2$, so the absolute error is at most $1200/(180\cdot2048^4 r^2)$.

The bounds use integer arithmetic, Machin's formula for $\pi$ with alternating arctangent bounds, and outward rounding for exponentials. For $0\le X<64$, odd and even Taylor sums of degrees 21 and 22 enclose $e^{-X/64}$ before six squarings. For $X\ge60$, $e^5>100$ gives $e^{-X}<10^{-24}$. The timing check bounds the inverse hyperbolic sine between 27.061 and 27.062 and uses $m>9$.
