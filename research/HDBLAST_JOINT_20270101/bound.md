# Two late radiation tests with unrestricted return counts

For the [inertial layer and spring](screen.py) with $d\ge .035$, more than **99.51%** of the opening comoving radiation energy survives to the first $H=.01$ cut. Radiation also supplies more than **99.50%** of the expansion constraint there. Both conclusions are conditional on the opening state and local equations below. They require no lower bound on how much heat returns.

The two tests measure different things. Write $s=R/R_a$ and $W=s^4 r/r_a$ for radiation density $r$. The second test compares the radiation term $2r$ with $E=H^2+z^2$, which includes gravity from the bulk. Let $M$ multiply the upper bound on the instantaneous thermal emission rate evaluated at the actual local temperature.

| Allowed rate relative to the model | $W_c$ exceeds | $2r_c/E_c$ exceeds |
|---:|---:|---:|
| $M=1$ | .99511 | .99503 |
| $M=1.5$ | .99267 | .99257 |
| $M=2$ | .99022 | .99011 |

The extra rows test sensitivity. They give no estimate of the physical accuracy of an instantaneous emission law.

## Conditions after acceleration

Use [local gravity at a symmetric wall](../HDBLAST_RESERVOIR_20270101/feedback.md), $H=\dot R/R$, $z^2=k/R^2$ with $k=0$ or $1$, and proper time in bulk units. Set $\rho=r+e$, $S=1+\rho$. The residual energy $e$, radiation $r$ and bulk contribution $U$ are nonnegative throughout. Assume a regular expanding solution with integrable powers, from opening $a$ to cut $c$, satisfying
$$
 H_a=.12886,\quad H_c=.01,\quad R_a>10^{26},\quad
 .00826\le r_a\le .00827,\quad U_a\le4.5\times10^{-7},\quad e_a\le e_*=10^{-9}.
$$
The opening interval for $r_a$ also follows from the other bounds and the constraint.

There is no new coherent drive. The residual can lose power to outgoing waves $O$ and heat $Q$. The bath emits thermal power $J$ and absorbs returning power $J_{\rm abs}$. All these rates and the total normal pressure $P$ including all contacts are nonnegative. Returns enter only through absorption and pressure. Let $K$ be the kinetic contribution to dilution, with $0\le K\le 2e$. Use
$$
 \begin{aligned}
 E&=\rho(2+\rho)+U, & \dot H&=z^2-2U-S(3K+4r)-P,\\
 \dot e&=-3HK-O-Q, & \dot r+4Hr&=Q+J_{\rm abs}-J,\\
 \dot U+4HU&=2S(O+J-J_{\rm abs})-2HP .
 \end{aligned}
$$
Thus $e\le e_*$ and $r\le\rho\le E/2$. While $H_c\le H\le H_a$, $z^2\le10^{-52}$ and $S<S_*=1.00831$. In fact
$$
 \dot H+2H^2=-z^2-2\rho^2-S(3K-4e)-P\le 4S_* e_*< 2H_c^2.
$$
This excludes an upward exit and ensures the cut is reached in finite time if evolution remains regular.

## A uniform bound on thermal emission

Use one outgoing combination with the [thermal measure](../HDBLAST_RETURNS_20270101/opacity.md) and [normalization](../HDBLAST_RESERVOIR_20270101/heat.md),
$$
 g=106.75,\quad \ell=4244281.461733577,\quad
 \Theta^4=\frac{180\ell^2 r}{\pi^2 g},\quad
 \beta=\frac{15\zeta(5)}{\pi^5 g},\quad J\le 4M\beta\Theta r f .
$$
At inward cosine $a\in[0,1]$, wall frequency $\omega$, $x=d\omega$ and $u=\omega/\Theta$, take
$$
 D=(1+a-x^2)^2+(1+a)^2 x^2,\qquad
 f=\int_0^\infty\frac{u^4\,du}{24\zeta(5)(e^u-1)}
 \int_0^1 3a\sqrt{1-a^2}\,\frac{4a}{D}\,da .
$$
The angular average is bounded by $1$ and, for $x>0$, by $\pi/x^4$. Indeed
$$
 D-4a=\left(x^2-\frac{1-a^2}{2}\right)^2+(1-a)^2\left(1-\frac{(1+a)^2}{4}\right)\ge0,
$$
$$
 D-\tfrac34 x^4=\left(\tfrac12 x^2-(1-a^2)\right)^2+(1+a)^2[1-(1-a)^2]\ge0,
$$
and $16\int_0^1 a^2\sqrt{1-a^2}\,da=\pi$. Put $q=d\Theta$. Below $u=1/q$ use the first bound and $e^u-1\ge u$. Above it use the second and
$$
 \int_{1/q}^\infty\frac{du}{e^u-1}=\log\left(1+\frac1{e^{1/q}-1}\right)\le\log(1+q).
$$
Consequently, with $L(q)=1/4+\pi\log(1+q)$,
$$
 f\le \frac{L(q)}{24\zeta(5)q^4},\qquad
 J\le\frac{M\Theta L(d\Theta)}{72\pi^3\ell^2 d^4}.
$$
At zero temperature take $J=0$. For positive temperature the last expression increases with $\Theta$ and decreases with $d$ since $qL'(q)<L(q)$. The constraint gives $\Theta\le112 h$ with $h=\sqrt{H/H_c}\ge1$. Since $L(q)/q$ decreases, taking $d_0=.035$ gives
$$
 \frac{J}{H}\le\frac{112 M L(112 d_0 h)}{72\pi^3\ell^2 d_0^4 H_c h}
 < j_M=9.758\times10^{-7}M.
$$

## From power to the two fractions

First bound $y=s^2 H$. The expansion inequality above gives $\dot y\le4S_*e_*s^2$. Since $d(s^2)/dt=2Hs^2$, set $\epsilon=2S_*e_*/H_c$ to obtain
$$
 H_c s^2\le y\le H_a+\epsilon(s^2-1),\qquad
 s^2\le\frac{H_a-\epsilon}{H_c-\epsilon}<12.9 .
$$
Discarding positive heating in the radiation equation gives
$$
 W_c\ge1-\frac1{r_a}\int_{t_a}^{t_c} s^4 J\,dt
 \ge1-\frac{j_M(s_c^4-1)}{4r_a}.
$$

Next combine the bulk contribution and the residual in $V=U+2S_*e$. The coefficient of $O$ in $\dot V$ is $2(S-S_*)\le0$. Pressure and absorption can only reduce $V$. Hence
$$
 \dot V+4HV\le2S_*J+8HS_*e_*,\qquad
 V\le V_* = \max\{4.5\times10^{-7},S_*j_M/2\}+2S_*e_* .
$$
The second inequality follows by multiplying the first by $s^4$ and using $V_a\le V_*$. Finally $U+2e\le V$ and $\rho^2/E\le E/4$, so
$$
 \frac{2r_c}{E_c}=1-\frac{U_c+2e_c+\rho_c^2}{E_c}
 \ge1-\frac{V_*}{H_c^2}-\frac{H_c^2+10^{-52}}4 .
$$

Run [bound.py](bound.py) with `python3 -IB bound.py`. It verifies the table using fractions, Machin's formula for $\pi$ and a positive exponential sum for $\log(4.92)<1.594$. The result is independent of a numerical trajectory. Whether a given pulse reaches the opening state, whether the assumed thermal law remains local during close encounters and whether the bulk solution stays regular are separate questions.
