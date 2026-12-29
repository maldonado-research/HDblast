# How much energy can the field take?

[Pump equations](action.md) · [Starting data](start.csv) · [Mode amplitudes](modes.csv) · [All bounds](transfer.csv) · [Verification](transfer.py)

**At unit coupling the first transfer can go either way. The field must still finish with more than three times its starting energy.** This holds even if the starting excitation is redistributed among the retained modes. With the simulated occupation spectrum fixed and arbitrary squeeze phases, the lower factor rises to 4.26, while the field stays below 1.52% of the total. A large relative gain can use very little of the pump.

Start at receiving radius 3.05 after the last drive and follow the unforced interval to radius 4. Use conformal time $t$ from the starting slice, ending at $L$. Hold $x,p$ and the total field energy $E_0$ fixed on that slice. By the [round equations](action.md), $H=(x^2+p^2)/2+E$ stays constant and all such preparations share the same expansion and duration. Each has its own pump motion. The statements concern the finite model at the saved initial data.

## Sharp power ranges

Write $m_n=n^2$, $V=g^2x^2$, $\omega_n=\sqrt{n^2+V}$. All sums include $1\le n\le M$. The power into the field is $J=E'=g^2xp\Delta$. With instantaneous mean counts $N_n$ per real oscillator, set $y_n=\operatorname{asinh}\sqrt{N_n}$. The [oscillator identities](../HDBLAST_SURFACE_FIELD_20261228/feedback.md) give
$$
 E=\sum_n m_n\omega_n N_n,\qquad
 \sum_n \frac{m_n(e^{-2y_n}-1)}{2\omega_n}
 \le\Delta\le
 \sum_n \frac{m_n(e^{2y_n}-1)}{2\omega_n}.
$$
Pure squeezed states with position variance $e^{\pm2y_n}/(2\omega_n)$ realize the endpoints. Varying just their phases covers the interval.

If only $E$ is known, introduce $\lambda<\omega_1^2/2$ and $\nu_n=\sqrt{\omega_n^2-2\lambda}$. Subtracting $\lambda\Delta$ changes each oscillator to frequency $\nu_n$ plus a constant. Its ground energy gives
$$
 E-\lambda\Delta\ \ge\ -\sum_n m_n\frac{(\omega_n-\nu_n)^2}{4\omega_n}.
$$
For equality prepare the product of the $\nu_n$ vacua. Its coordinates are
$$
 E_\lambda=\sum_n m_n\frac{(\omega_n-\nu_n)^2}{4\nu_n},\qquad
 \Delta_\lambda=\sum_n\frac{m_n}2\left(\frac1{\nu_n}-\frac1{\omega_n}\right).
$$
The derivative of $E_\lambda$ is $\lambda\sum_n m_n/(2\nu_n^3)$. Starting from zero at $\lambda=0$, $E_\lambda$ grows without bound toward both domain ends. At $E>0$ the negative and positive roots of $E_\lambda=E$ give the sharp lower and upper limits on $\Delta$. The allowed pure squeezes at fixed energy are connected by varying the energy shares and phases. At $E=0$ both limits vanish. Scale by $g^2xp$ and sort the endpoints to bound $J$.

| B, 320 cells and 256 levels | Simulated starting power | Fixed spectrum | Fixed energy |
|---|---:|---:|---:|
| $g=1$ | 0.06942 | [−0.08736, 0.08896] | [−0.10798, 0.10871] |
| $g=3$ | 4.384 | [−5.395, 5.895] | [−7.244, 7.404] |
| $g=6$ | 26.464 | [−34.794, 40.273] | [−52.286, 53.627] |
| $g=10$ | −4.080 | [−11.814, 10.071] | [−16.339, 15.912] |

These rounded extrema are attainable as instantaneous data. The common drive from vacuum need never prepare them. The [separate evolutions](forks.csv) test specific preparations.

## What a changing pump forces

Along any one pump trajectory propagate a test vacuum at each level. Its instantaneous coefficients satisfy
$$
 \alpha'=-i\omega\alpha+q\beta,\qquad
 \beta'=i\omega\beta+q\alpha,\qquad
 q=\frac{\omega'}{2\omega}=\frac{g^2xp}{2\omega^2},\qquad
 (\alpha,\beta)(0)=(1,0).
$$
Set $r=\operatorname{asinh}|\beta|$. Suppress the level index. The actual initial state with $y_0=\operatorname{asinh}\sqrt{N(0)}$ obeys
$$
 |r-y_0|\le y(t)\le r+y_0,\qquad
 |r'|,\ |y'|\le |q|.
$$
Indeed the instantaneous annihilator combines the initial annihilator and creator with coefficient magnitudes $\cosh r,\sinh r$. Acting on a purification, the two input vectors have norms $\sinh y_0,\cosh y_0$. Apply the two triangle inequalities. Applying the same argument to infinitesimal steps yields the speed bounds, interpreted by integration at zeros. These comparisons allow mixed states.

### An exact lower bound even with unknown energy shares

All eight unit-coupling cases lie in the following box,
$$
 9\le M\le512,\quad 3.164\le H\le3.165,\quad E_0\le0.002651,\quad
 0.3468\le x_0\le0.347,\quad p_0>0,\quad 0.1615\le L\le0.1616.
$$
First $|p|\le2.517$, hence $x\le0.754$. Up to any first zero of $p$, the frequency increases, giving $r_n\le d_n=\tfrac12\log(\omega_n(t)/\omega_n(0))$. Write $D=0.754^2-0.3468^2$ and $E_v=\sum m_n\omega_n\sinh^2 r_n$ for the test vacuum on this same motion. Then
$$
 E_v\le\sum_n\frac{m_n(\omega_n(t)-\omega_n(0))^2}{4\omega_n(0)}
 \le\frac{D^2}{16}\sum_n\frac1n .
$$
Use $\sinh y\le\sinh r+e^r\sinh y_0$ and the triangle inequality for the weighted Euclidean norm. Since $\omega_n(t)/\omega_n(0)<1.19$,
$$
 \sqrt E\le\sqrt{E_v}+1.19\sqrt{E_0},\qquad E<0.132 .
$$
It follows that $p^2=2(H-E)-x^2>2.34^2$, ruling out a first zero. The bounds hold throughout.

For the lower estimate keep just the first nine levels. Let $\theta(t)=\int_0^t\omega\,ds$, $a=e^{i\theta}\alpha$ and $b=e^{-i\theta}\beta$. Then $b'=qe^{-2i\theta}a$ and $|a-1|\le\cosh d-1$ by integrating $|a'|\le q\sinh d$. Project the integral for $b(L)$ onto the direction $e^{-2i\theta(L/2)}$. For $W=\sqrt{n^2+0.754^2}$ the phase offset is at most $W|2t-L|<1.57$. Thus
$$
 |b(L)|\ge\int_0^L q(t)\cos(W|2t-L|)\,dt
        -0.17\left[\frac{D}{4(n^2+0.3468^2)}\right]^3 .
$$
The error bounds $\sinh d(L)-d(L)$ by the power series and $d(L)<0.12$.

The rational calculation in `certificate()` divides $t/L$ into 128 pieces. On $[u,v]$ it uses
$$
 q\ge\frac{(0.3468+2.34\cdot0.1615u)2.34}
 {2[n^2+(0.347+2.517\cdot0.1616v)^2]} .
$$
Use the largest allowed angle and the cosine polynomial through the negative sixth-order term. The nine positive lower bounds, squared and weighted at $x(L)\ge0.3468+2.34\cdot0.1615$, give $\sqrt{E_v(L)}>0.146$. Finally $\sinh r\le\sinh y+\cosh r\sinh y_0$ and $\sqrt{\omega(L)/\omega(0)}\cosh r\le(1+1.19)/2$. Hence
$$
 E(L)>(0.146-1.095\cdot0.0515)^2>0.008>3E_0 .
$$
This rational check certifies an implication for inputs inside the box. The preceding shell evolution supplies those inputs numerically.

## Tighter limits with a known initial spectrum

The [table](transfer.csv) also encloses all times (`E_floor`, `E_ceiling`) and the last time (`E4_lo`, `E4_hi`) given $N_n(0)$. For B at unit coupling on the reference grid, $E_0=0.002650$ and the final interval is approximately $[0.01130,0.04798]$. At $g=10$ the method leaves essentially the full energy range open.

To retain phase cancellation, use the disk coordinate $z=\beta/\alpha$ of the **test vacuum in the instantaneous basis**. The saved [mode amplitudes](modes.csv) use the free basis and are converted separately. The equation $z'=2i\omega z+q(1-z^2)$ acts by isometries of $|dz|/(1-|z|^2)$, as follows from $|\alpha|^2-|\beta|^2=1$ and the induced fractional linear map. Distance from zero is $r$.

On each time step of length $h$, freeze $\omega,q$ at the midpoints of their enclosing ranges and propagate a comparison vacuum by the constant two-by-two matrix exponential. If its initial distance from zero is $r_c$, it stays within $s=r_c+h|q_c|$. The distance between true and comparison vacua increases by at most
$$
 h\left[\delta\omega\sinh(2s)+\delta q\cosh(2s)\right],
$$
where the deltas are half-widths. Apply the inverse true flow to both paths. One is stationary and the other's speed is the norm of the difference of vector fields evaluated on the comparison path. Bounding $|1-z^2|\le1+|z|^2$ gives the formula. Accumulate these errors and combine with the triangle and speed bounds on $y$.

Each step starts with $|p|\le\sqrt{2H}$ and the corresponding displacement bound. Four passes bound frequencies and mixing, then $y$, $\Delta$, and $p'=-x(1+g^2\Delta)$. Integrating the derivative ranges from the left endpoint encloses both endpoints and the whole step. Intersect the resulting energy range with $E=H-(x^2+p^2)/2$. The last step also encloses the final point. The procedure does not assume constant pump motion within a step.

Run **python3 -IB transfer.py** to check the table and rational inequalities. Use **--write** to regenerate. The 128-step calculation gives the factors at the top for both sources on all four grids. A 256-step check gives a lower factor above 4.42 and a share below 1.51%. These disk computations use floating point without certified rounding. They bound a family of initial phases conditional on the model. They provide no error estimate for the shell simulation.

## Dependence on the cutoff

At fixed $V,E>0$ let $S_M=\sum m_n/\omega_n^3=\log M+O(1)$. The two support roots tend to zero since at any fixed nonzero admissible $\lambda$ the energy sum diverges. Expanding there gives $E_\lambda=\lambda^2 S_M/4+O(|\lambda|^3)$ and $\Delta_\lambda=\lambda S_M/2+O(\lambda^2)$ with bounded remainder coefficients. Thus the sharp energy-only limits grow as $\pm\sqrt{E\log M}$.

Smooth histories can obey stronger estimates. Suppose $H$ and $B(0)=\sum n|\beta_n(0)|$ are uniformly bounded for a family of pure input states. Here $\beta_n$ belongs to the actual state. On a fixed unforced interval, $|\Delta|\le2H+B(t)$ since $|\alpha|\le1+|\beta|$. Use the rotating coefficients above with the actual initial values. We have $|a|\le\sqrt{1+H}$, $|a'|=O(n^{-2})$ and $q/\omega=O(n^{-3})$. From $(xp)'=p^2-x^2-g^2x^2\Delta$, its derivative $(q/\omega)'$ is $O((1+B)n^{-3})$. Integrating $b'=qae^{-2i\theta}$ by parts therefore gives
$$
 |b_n(t)-b_n(0)|\le C n^{-3}\left[1+\int_0^t(1+B(s))\,ds\right]
$$
with $C$ independent of $M$. Multiply by $n$, sum and apply Grönwall's inequality. This bounds $B$, hence power, uniformly in $M$. An initial $O(n^{-3})$ tail stays of that order, giving energy and force tails above level $K$ of order $K^{-2}$ and $K^{-1}$ respectively. This conditional estimate leaves the existence of a continuum theory open.
