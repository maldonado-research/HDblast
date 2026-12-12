# How much can a compact field heat the shell?

For the example below, an ordinary compact field with one unit of anomaly can increase the radiation measure $a^4r$ by **less than 1.2 parts per million** on its first monotone climb to the barrier. This bound applies to thermal diffusion in linear response. A different source of heat or a different field model changes the question.

## Normalization and bias

Use natural units, receiver proper time $t=\tau/L$, $u=d\phi/dt$, $H=d\ln a/dt$ and a canonical field $\Phi=\sqrt{6}M_4\phi$. With $D=\pi^2 g/30$, the [shell normalization](model.md) gives

$$
D T^4=6M_4^2r/L^2,\qquad LT=C r^{1/4},\qquad
C=(6/D)^{1/4}\sqrt{M_4L}.
$$

Assume the angle coupling to topological charge is $\Phi/f$, with constant $f>0$. Use the diffusion convention $\kappa=\Gamma_{\rm CS}/(2T^4)$, where $\Gamma_{\rm CS}$ is the equilibrium variance growth per physical volume and time. Assume local friction $\Upsilon=\kappa T^3/f^2$ and that this channel alone heats the bath. Then

$$
\dot r+4Hr=\gamma u^2,\qquad \gamma=L\Upsilon=K r^{3/4},\qquad
K=\frac{\kappa C^3}{(fL)^2}.
$$

Dots denote derivatives with respect to $t$. At $r>0$ the absolute bias per unit topological transition in units of temperature is

$$
\epsilon=\frac{|d\Phi/d\tau|}{fT}
=\frac{\sqrt{6}M_4|u|}{f C r^{1/4}}.
$$

Use $g=16$, $\kappa=10^{-5}$ and require $\epsilon\le\epsilon_{\max}=0.1$ for this example. These choices illustrate a consistency test. They do not establish equilibrium or a microscopic rate.

## A bound on the initial radiation

Write $R=a^4r$. The heating law gives two useful identities.

$$
\frac{d\ln R}{dt}
=\frac{\kappa C}{D}\epsilon^2 r^{1/4}
=\frac{\kappa}{D}\epsilon\frac{\sqrt{6}M_4}{f}|u|.
$$

Since $r^{1/4}=R^{1/4}/a$, the first identity implies

$$
R_i\ge\left[R_f^{-1/4}
+\frac{\kappa C\epsilon_{\max}^2}{4D}
\int_{t_i}^{t_f}\frac{dt}{a}\right]^{-4}
$$

for any positive target $R_f$. On a regular finite interval with $a>0$ the right side is positive. Taking the initial time down to the start of any positive branch excludes a continuous launch from zero within this bias limit. For a moving field the formal equation with $r^{3/4}$ alone admits branches that leave zero. Such branches cannot obey the bound all the way to onset.

For fixed $K>0$, the more detailed check uses $Y=a r^{1/4}$. Then $\dot Y=Ka u^2/4$ and the bias limit requires

$$
Y_i\ge\max_{s\in[t_i,t_f]}
\left[
\frac{a(s)|u(s)|}{\epsilon_{\max}}\sqrt{\frac{D K}{\kappa C}}
-\frac K4\int_{t_i}^{s}a u^2\,dt
\right].
$$

This is an exact bias test for a prescribed history and positive seed. Changing the seed generally changes the history through gravity and friction.

## Field range

Now assume a single compact scalar of period $2\pi F$, a single-valued potential and integer anomaly magnitude $N\ge1$, so $f=F/N$. The [specified potential](../HDBLAST_RETURN_FEEDBACK_20261212/post/check.py) increases strictly from $\phi=0$ to $\phi_c=0.0012$. Any periodic potential reproducing that part of the climb must have a longer period or two points of different potential would represent the same field. Thus

$$
2\pi F>\sqrt{6}M_4\phi_c.
$$

For a monotone first climb the total field variation is $\sqrt{6}M_4\phi_c$. Integrating the second identity gives

$$
\ln(R_c/R_i)
\le \frac{\kappa\epsilon_{\max}}{D}\frac{\sqrt{6}M_4\phi_c}{f}
<\frac{2\pi N\kappa\epsilon_{\max}}{D}
\simeq 1.19366\times10^{-6}N .
$$

Even doubling $R$ on this climb would require $N\ge580690$. This is a necessary condition, independent of $L$. For a path with reversals use the total variation $\int |u|\,dt$ in place of $\phi_c$ in the first inequality. The one-period estimate need no longer hold.

As a separate check, $M_4=2.435\times10^{18}$ GeV and $L=50$ micrometers give $F>1.1391\times10^{15}$ GeV and $K<6.418\times10^{-14}N^2$. A small local ratio $T/f$ alone cannot guarantee a consistent potential across the required excursion. The period argument does not cover a noncompact field, a potential that changes branch after a winding, or a different coupling law. None of these tests establishes how a bath forms from vacuum.

## How much kinetic energy can the seed use?

Here $i$ means the cut just after seeding. Let $v>0$ be the incoming field velocity at the cold cut. Assign a fraction $0<\delta<1$ of its kinetic energy to radiation, so $r_i=\delta v^2/2$ and $u_i=v\sqrt{1-\delta}$. This preserves $e_i=V_i+v^2/2$. We ask whether the field can reach the crest on its first climb while the shell is still contracting and $a^2>2\mu$.

For the two numerical cuts, project the mass at fixed $H_i$ and define

$$
\mu_i=a_i^4[H_i^2+a_i^{-2}-e_i(2+e_i)],\qquad
z=\frac{a_i}{\sqrt{2\mu_i}},\qquad e_*=e_i z^6,\qquad
h_*=\sqrt{e_*(2+e_*)-1/(2a_i^2)}.
$$

On the climb $V'\ge0$, $u>0$ and the escape power $b^2u^2$ is nonnegative. The [shell equations](../HDBLAST_HEAT_RESPONSE_20261212/theory.md) give $\dot\mu\ge0$, so $1\le a_i/a\le z$. Also $d(a^6e)/dt=a^6[H(6V+2r)-b^2u^2]\le0$, hence $e\le e_*$. The junction equation with $\mu/a^4<1/(2a^2)$ gives $|H|\le h_*$. The scalar equation gives

$$
\frac{d(a^3 u)}{dt}=-a^3[(b^2+\gamma)u+V']\le0.
$$

**Lower bound from the bias.** At $K>0$ substitution into the initial bias test gives $\sqrt\delta\ge X(1-\delta)$ or, equivalently,

$$
\delta\ge m(X),\qquad
m(X)=\left(\frac{2X}{1+\sqrt{1+4X^2}}\right)^2,\qquad
X=\frac{\sqrt{2}D K v}{\kappa C\epsilon_{\max}^2}.
$$

Since $a^3u$ decreases and $a r^{1/4}$ cannot decrease, $\epsilon\le z^2\epsilon_i$. Thus $\delta\ge m(z^4 X)$ **suffices for the bias limit** up to the first crest, reversal, turn or radius boundary. It does not ensure the field reaches the crest. At $K=0$ the decoupled limit has zero bias.

**Upper bound from the climb.** Write $E=V+u^2/2$, $d=\phi_c-\phi_i$, $w=3h_*z^3 d$. From $dE/d\phi=-(3H+b^2+\gamma)u\le3h_* z^3 u_i$, reaching $V_c$ requires $V_c-V_i\le u_i^2/2+w u_i$. Thus any $K\ge0$ requires

$$
\delta\le1-\left(\frac{\sqrt{w^2+2(V_c-V_i)}-w}{v}\right)^2.
$$

## Too much friction can also prevent the climb

There is a separate bound on $K$ for **every positive seed**, even without imposing the bias limit. Set $B=3h_*z^3v$, so $dE/d\phi\le B-\gamma u$. A successful climb needs $E(\phi)\ge V_c-B(\phi_c-\phi)$. With $x=\phi/\phi_c$ the cubic barrier has $V_c-V=V_c(1+2x)(1-x)^2$. Put $q=V_c(1+2\phi_i/\phi_c)/\phi_c^2$ and $s=\phi_c-\phi$. Then $u^2/2\ge q s^2-Bs$, hence $u\ge\sqrt{2q}\max(s-B/q,0)$. Integration gives

$$
\int_{\phi_i}^{\phi_c}u\,d\phi\ge J=\sqrt{q/2}\max(d-B/q,0)^2 .
$$

For $\psi=r^{1/4}>0$, contraction gives $d\psi/d\phi=K u/4-H\psi/u\ge K u/4$. Therefore $\psi\ge W(\phi)=\psi_i+(K/4)\int_{\phi_i}^\phi u\,d\phi$. Since $\gamma u=K\psi^3u\ge d(W^4)/d\phi$, the radiation transfer obeys

$$
(\psi_i+KJ/4)^4-r_i\le\int_{\phi_i}^{\phi_c}\gamma u\,d\phi
\le E_i-V_c+Bd .
$$

The upper inequality follows by integrating the bound on $dE/d\phi$. For $J>0$ and $P=e_i-V_c+Bd>0$ this requires

$$
K\le\frac{4(P^{1/4}-r_i^{1/4})}{J}<\frac{4P^{1/4}}{J}.
$$

A cold branch with $r=0$ throughout does not obey the positive-seed derivation.

## Numbers for the two cuts

[Calculator](seed_bounds.py) results at 16,384 launch steps and $L=50$ micrometers are rounded below. The first two columns test $K=1000$. The remaining bounds hold independently of the microscopic normalization.

| Mixture | Minimum initial $\delta$ for bias | Sufficient $\delta$ for bias on climb | Upper bound on $\delta$ for crest | Upper bound on $K$ for any positive seed | Upper bound on $K$ at $\delta=10^{-4}$ |
|---|---:|---:|---:|---:|---:|
| 0 | $1.346\times10^{-11}$ | $2.532\times10^{-11}$ | 0.330592 | 211,610 | 183,718 |
| 1 | $1.270\times10^{-11}$ | $2.359\times10^{-11}$ | 0.311882 | 211,985 | 183,634 |

The same formulas on the 8,192-step cuts change the two $K$ bounds by less than one unit each. The estimates condition on the numerical cuts. They leave open what produces the seed and whether successful climbs lead to sustained expansion. To reproduce a row, run `python -I -B launch.py 16384 0 /tmp/cut0.json` then `python -I -B seed_bounds.py /tmp/cut0.json`. Use mixture 1 for the second row.
