# A sufficient condition for expansion with many waves

If the scalar is already on a broad high part of its potential, can the waves and charges still prevent expansion? **Within the conditions below, expansion is forced even without a small bound on their share of the available excess energy.** The conditions apply to a proposed starting state. They do not show that either archived signal delivers that state.

## 1. Entry data and result

Use the [finite shell model](../HDBLAST_MANY_WAVES_20261213/model.md) with any allowed finite set of modes, including both curl signs, the same charge, canonical cutoff and subtraction ranges, $4.699<a_0<4.7$ and $|\Delta|<10^{-17}$. Replace the potential on the interval under study with a function with locally Lipschitz derivative. Optionally include radiation of density $R\ge0$ and pressure $R/3$ by adding $-\Gamma u$ to the scalar acceleration and setting $\dot R=-4HR+\Gamma u^2$, with constant $\Gamma\ge0$. Write
$$
 r_+=\epsilon Q_+/\alpha^4+R,\qquad
 z=u^2/2+r_+,\qquad E_+=V+z,\qquad e=E_+-\xi H^2 .
$$
The original model has $R=\Gamma=0$. This added radiation law is a phenomenological comparison. It does not derive heat from quantum currents.

Start the elapsed proper clock at a regular state with
$$
 .999\le\alpha_s\le1,\qquad -.0138\le H_s<0,\qquad
 E_+(0)\le E,\qquad \phi(0)=\phi_s .
$$
Keep the incoming amplitude bounded and piecewise continuous, with $\int_0^T F\,dt\le I=.00001$. Reflection $P_r=(j_{\rm in}-b_s u)^2$ evolves with the scalar. Assume $V\ge v$ within distance $W$ of $\phi_s$ in **both** directions, with $v$ denoting a density floor here. For $\Gamma=1$ it suffices to use $W_1$ instead. Widths use the actual scalar coordinate $\phi$.

| Density cap $E$ | Potential floor $v$ | Deadline $T$ | Width $W$ | Width $W_1$ | Momentum test $J_1$ in Section 3 |
|---:|---:|---:|---:|---:|---:|
| .01302 | .01269 | 4.7 | .14 | .045 | .0050 |
| .01302 | .01263 | 6.8 | .22 | .059 | .0065 |
| .01313 | .01269 | 5.8 | .20 | .058 | .0064 |
| .01320 | .01270 | 6.6 | .24 | .066 | .0073 |
| .01320 | .01268 | 8.7 | .32 | .077 | .0085 |

**Every row guarantees $H>0$ at some time by $T$.** The radius remains above $.962$ times its entry value up to the first zero of $H$. For continuous forcing with $|j_{\rm in}|\le .01$ and $|\phi|\ge.0012$ at that zero, $\dot H>0$ there. Section 3 removes the backward width requirement under additional conditions. No duration of later expansion is claimed.

## 2. Proof by comparison of squared radii

Let $r=.962$, $y=(\alpha/\alpha_s)^2$, $h=-\log(\alpha/\alpha_s)$ and $P(t)=\int_0^t P_r\,dt$. Work while $H\le0$ on any prefix to $T$. Provisionally stop at $H=-.03$, $y=r^2$, the edge of the scalar interval or $U=E_+-v=.001$. We have $0\le z\le U$. The [trace bound](../HDBLAST_MANY_WAVES_20261213/turn.md) gives $|\mathcal T_+|\le .000314\sqrt z/\alpha<\tau=.000011$ since radiation contributes no trace here. The signed energy law, with the optional damping work canceled by radiation gain, gives
$$
 \dot U+P_r=F+\dot h(3u^2+4r_+-\mathcal T_+)
 \le F+\dot h(6U+\tau).
$$
Multiplying by $\exp(-6h)$ and using $h\le(1-r)/r$ gives
$$
 U+P\le B y^{-3}\le D,\qquad B=E-v+I+.00000045,\qquad D=B/r^6<.001 .
$$
Here $D$ is an energy cap, distinct from the microscopic excitation in the earlier notation. Hence $|u|\le\sqrt{2D}<.038$, $1<1+e<1.014$ and the total travel is at most $T\sqrt{2D}<W$. For unit friction $R(t)\ge\int_0^t u^2 dt'$ by contraction, so the travel is at most $\sqrt{TD}<W_1$ by Cauchy–Schwarz.

With $d=\xi H^2$ and $\mathcal D=1+2\xi(1+e)$, completing the square in the acceleration law gives
$$
 \mathcal D(\dot H+2H^2)
 =-a^{-2}+4V+2V^2-2(z-d)^2-(1+e)u^2
 +(1+e)\mathcal T_++2\Delta-F-P_r .
$$
Use $u^2\le2(By^{-3}-P)$, $0\le d<2.2\times10^{-48}$, $|z-d|\le D$ and $\xi<2.4\times10^{-45}$. A subtraction of $10^{-12}$ covers $2|\Delta|$ and the effect of dividing the positive potential term by $\mathcal D$ since $4V+2V^2<1$. Dropping the denominator on negative terms gives a lower bound. For $r^2\le y\le1$ the chord bound $y^{-2}\le 1+\ell(1-y)$ holds with $\ell=(1+r^2)/r^4$. Thus
$$
 \begin{aligned}
 L&=2(1.014)B,\qquad A=(4.699\cdot .999)^{-2}+L(1+\ell),\\
 C&=4v+2v^2-2D^2-1.014\tau-10^{-12}+L\ell,\\
 \dot H+2H^2&\ge C-A/y+2P-F-P_r,\\
 \ddot y&\ge 2Cy-2A-2F-2P_r+2\beta P,\qquad \beta=2r^2 .
 \end{aligned}
$$
Since $C-A/r^2>.0006$, integration gives $H\ge-.0138-.06h-I-D>-.03$. At a first zero with the additional restrictions in Section 1, $b_s\le .08$ and $F+P_r\le .01^2+(.01+.08\cdot .038)^2<.0006$, proving strict acceleration.

Let $k=\sqrt{2C}$, $b=.0138+I$ and
$$
 w(t)=A/C+(1-A/C)\cosh(kt)-(2b/k)\sinh(kt).
$$
In the linear comparison, the incident term can cost at most $2I$ in initial velocity because both response kernels $\sinh(kt)/k$ and $\cosh(kt)$ are increasing. For the reflected flux, integrating the term in $P$ leaves
$$
 y(t)\ge w(t)-2\int_0^t K(t-s)P_r(s)\,ds,\qquad
 K(x)=\sinh(kx)/k-\beta(\cosh(kx)-1)/k^2 .
$$
The analogous derivative bound replaces $w,K$ by their derivatives, using the positive derivative of the original response kernel on the nonnegative acceleration residual. Since $\beta>k$, $K'(x)\le1$ and the maximum of $K$ for $x\ge0$ is $1/(\beta+\sqrt{\beta^2-k^2})<.28$. The positive term in accumulated reflection matters because reflected energy is no longer available as kinetic energy.

The [rational checks](shoulder.py) verify $C-A>kb$ and
$$
 y\ge\min w-.56D
 =\frac{A+\sqrt{(C-A)^2-2Cb^2}}C-.56D>r^2,
 \qquad \dot w(T)>2D .
$$
All provisional exits are excluded. The bounded-state continuation argument of the shell model applies on this finite interval. If $H\le0$ through $T$, then $\dot y(T)\ge\dot w(T)-2D>0$, a contradiction.

## 3. When the high potential is needed on only one side

Now set $j_{\rm in}=0$ after entry, $\phi_s\ge.0012$ and use only negative curl modes, allowing zero coefficients with zero magnetic field. Require $V\ge v$ and $V_\phi\le0$ only from $\phi_s$ to $\phi_s+W$ (or $\phi_s+W_1$ for unit friction). The new entry condition is
$$
 J(0)>3\times10^{-7}\quad(\Gamma=0),\qquad
 J(0)>J_1\quad(\Gamma=1),\qquad
 J=\alpha^3 u+\frac{\epsilon B_{\rm shell}}{\lambda}
 \sum_{c_i<0}\frac{x_i^2}{2c_i} ,
$$
where $B_{\rm shell}$ is the scalar coupling. Then the conclusion holds with a strict first turn.

Indeed $J\le\alpha^3u$, so the scalar starts moving forward. The magnetic equation $x'_i=c_i y_i$ in conformal time gives
$$
 \dot J=-\alpha^3[(b_s^2+\Gamma)u+V_\phi].
$$
Suppose the scalar first returns to $\phi_s$ before or at the first zero of $H$. All preceding estimates hold up to the return, where $J\le0$. Define $G(\phi)=\int_{\phi_s}^\phi (b_s^2+\Gamma)\,d\phi'$. The [coupling law](https://github.com/maldonado-research/HDblast/blob/d6a50c9e8f90b96360e22bfc9d8c54b17659b285/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) implies $b_s^2\le .08^2(\phi/.0012)^{-4.4}$ on this side. Integration by parts with $G=0$ at both endpoints gives
$$
 J(0)\le\int\alpha^3\,dG=-\int G\,d(\alpha^3)
 \le(1-r^3)(2.5\times10^{-6}+\Gamma W_\Gamma),
$$
where $W_0=W$. This contradicts the entry condition. Intermediate reversals of $u$ are allowed.

For example, a shoulder $V=(\sqrt{2p}-m f(\phi))^2/2$ with $p=.01272$, $f(\phi_s)=0$ and $0\le f'\le1$ loses at most $.16m(\phi-\phi_s)$ in potential. The last row allows $m=.003$ with unit damping and $m=.00075$ without damping. A smooth join uses $f'(\phi_s)=0$. A steeper shoulder can still work outside this sufficient test.
