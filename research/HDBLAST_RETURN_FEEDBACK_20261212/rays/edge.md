# Two pulses that cannot finish the first climb

Both exploratory mixtures below leave the scalar with more energy than the barrier height when the direct pulse ends. The remaining friction is enough to prevent either one from reaching the crest. This conclusion uses an inequality on the last-ray states. It does not require continuing the numerical trajectories.

| Mixture $f$ | Last displacement $\phi_0$ | Scalar energy above the barrier $X_0-A$ |
| ---: | ---: | ---: |
| −1.134765625 | 0.00092714078 | $5.787762\times10^{-6}$ |
| 1.8154296875 | 0.00092604466 | $1.713949\times10^{-6}$ |

The [calculation](edge.py) runs the [double-null solver](README.md) with $\theta=\theta_c+f(\theta_o-\theta_c)$ using the center and offset angles. The [results](edge.json) at 512 and 1,024 intervals per direction agree to within $2\times10^{-12}$ in the excess. These mixtures were chosen after exploring the response. The inequalities below are conditional on the numerical inputs and the model continuing regularly.

## A short comparison interval

Write $X=V+u^2/2$, $e=X+r$, $q=d-\phi$ and start the receiver clock at the end of the pulse. The numerical states satisfy

$$
4.699<a_0<4.70,\quad -.014<H_0<-.013,\quad
.000925<\phi_0<.000928,\quad u_0>0,\quad r_0\ge0,\quad
e_0<.0131,\quad 0<X_0-A<5.8\times10^{-6}.
$$

Here $A=.01272$, $d=.0012$ and $V=A(\phi/d)^2(3-2\phi/d)$ up to the crest. Until the first stop, crest or time 0.04, take $4.69\le a\le4.70$ and $-.018\le H\le-.012$ provisionally. Then $b^2<.02$ by the decreasing coupling on this interval of displacement. Since $\dot e=-H(3u^2+4r)-b^2u^2$, we have $e\le .0131(4.70/4.69)^6<.0135$. Substituting the junction condition into the local acceleration gives

$$
\dot H=-a^{-2}+2e(2+e)-2H^2-(1+e)(3u^2+4r)-b^2u^2 .
$$

Using $0\le3u^2+4r\le6e$ gives $-.08<\dot H<.01$. Neither $H$ boundary is reachable by 0.04, and $a\ge4.699\exp(-.018\cdot.04)>4.69$. The provisional bounds persist.

## A minimum cost for the remaining distance

On the climb $D=1+3H+b^2\ge.946$ and $V'=6A\phi q/d^3>200^2q$ below the crest. Suppose the field reaches $q=\delta=5\times10^{-6}$. Until that time $\dot X=-Du^2\le0$, so

$$
u\ge\sqrt{2[V(d-\delta)-V(\phi)]}
\ge 200\sqrt{q^2-\delta^2}\ge 200(q-\delta).
$$

The identity $dX/d\phi=-Du$ and $q_0>.000272$ then require

$$
X_0\ge V(d-\delta)+.946\cdot100(.000272-\delta)^2
>A+6.08\times10^{-6}.
$$

This contradicts both upper bounds on $X_0$. In particular, the first climb must stay more than $5\times10^{-6}$ short of the crest.

It cannot continue indefinitely below this level. While moving upward, $\ddot q=Du+V'\ge200^2q$. Integrate this inequality backward from any time $t$ on the climb. The initial slope in reversed time is $u(t)\ge0$, so comparison with the hyperbolic cosine gives $q_0\ge q(t)\cosh(200t)$. With $q_0<.000275$ and $q(t)>\delta$, this forces $t<\operatorname{arcosh}(55)/200<.024$. The first reversal therefore occurs inside the comparison interval. No conclusion follows here about later attempts.

Run `python -I -B edge.py --research ../.. --output /tmp/edge-results.json` from this directory. The script checks the central numerical thresholds with rational arithmetic. It does not certify the numerical trajectories.
