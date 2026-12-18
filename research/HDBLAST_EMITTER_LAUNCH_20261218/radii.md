# Which fixed emitting radius delivers the most radiation?

[Overview](README.md) · [Common launch and first light](launch.md) · [Earlier fixed-radius proof](../HDBLAST_STATIC_EMITTER_20261218/optimum.md) · [Arithmetic checks](limit.py)

Start the emitter and receiver on the same Schwarzschild-time slice in the mass-8 vacuum gap. The receiver expands from radius 2 to radius 6. In each of the two identical interiors the emitter stays at a fixed radius $e<2$ and encloses a regular anti-de Sitter core. Impose the dominant energy condition on its total surface stress, allow only outgoing radial null radiation and assume perfect absorption by the receiver.

**Result.** There is a threshold $1.635<e_{\rm DEC}<1.636$. Below it the initial static layer violates the stress condition. At equality the source cannot discharge. For every $e_{\rm DEC}<e<2$, maximum allowed power almost everywhere from launch uniquely maximizes the total radiation delivered by radius 6. This optimum increases strictly with $e$. Its supremum is the limit $e\uparrow2$, where the initial gap shrinks to zero.

The comparison fixes the initial mass parameter in each interior. Local source energy and source proper time vary with radius. The result concerns total radiation and does not optimize its visible fraction.

## The threshold and the travel time

Use the [static layer junction](../HDBLAST_STATIC_EMITTER_20261218/source.md) with retarded time $u$ and mass $\mu$. Put

$$
 A=\sqrt{1+e^2},\qquad D=\sqrt{A^2-\mu/e^2},\qquad C_e=2A-1/A .
$$

The initial emitter must be outside the vacuum horizon $r_h$, where $1+r_h^2-8/r_h^2=0$. For $r_h<e<2$ the allowed retarded power obeys

$$
 0\le\mathcal P=-\frac{d\mu}{du}\le L_e(\mu)
 =2eD^2(A-D)(4D-C_e).
$$

At $\mu=8$ the sign of $4D-C_e$ is the sign of

$$
 16D^2-C_e^2=12(1+e^2)+4-\frac1{1+e^2}-\frac{128}{e^2}.
$$

This expression increases strictly, with opposite signs at $1.635$ and $1.636$. Its zero defines $e_{\rm DEC}$. At equality $L_e(8)=0$ and $L_e$ is locally Lipschitz in mass. The inequality $0\le(8-\mu)_u\le K(8-\mu)$ near launch for some finite $K$ keeps $\mu=8$ forever. For larger radii the power ceiling is positive at every $0<\mu\le8$ because $D$ increases as mass decreases.

The stress threshold already ensures that a light signal at launch can arrive **before the receiver reaches radius 4**. In the initial gap put $f_8(r)=1+r^2-8/r^2$. The travel delay in retarded time from the [common slice](launch.md) is

$$
 d(e)=\int_e^2\frac{dr}{f_8(r)} .
$$

Write $B=9/8$, $z=1/a$ and $H_0(z)=\sqrt{17/64-z^2+8z^4}$ for the receiver's free expansion rate. The [first-light bounds](bounds.py) give $e_{\rm DEC}>1.63577309$ and

$$
 d(1.63577309)<\int_{.25}^{.5}\frac{dz}{(B+H_0)H_0}.
$$

The right side is the receiver's free retarded time to radius 4. Since $d$ decreases strictly with $e$, every admissible radius has a nonempty interval of potential reception.

## How the power ceiling varies with radius

Set $t=D/A$. Rationalizing $A-D$ gives the useful factorization

$$
 K_e(\mu)=\frac{L_e(\mu)}{\mu}
 =\left(2e+\frac3e\right)\frac{2t^2}{1+t}
 \left(1-\frac{4\mu}{e^2(3+2e^2)(1+t)}\right).
$$

Use the continuous value at zero mass. At fixed positive mass, $t$ increases with $e$, the first factor increases for $e>\sqrt{3/2}$ and the last factor increases from a nonnegative value on the admissible branch. Consequently the allowed power at the same mass increases strictly with radius. At fixed radius $K_e$ decreases with mass, and $K_e(\mu)\le 2e+3/e\le 5.5$.

We will use a uniform upper bound $L_e\le L_2<18.1$, evaluating $e=2$ only as a limit. There $L_2=100t^2(1-t)(4t-1.8)$ with $\sqrt{.6}\le t\le1$. Its derivative has the sign of $-16t^2+17.4t-3.6$, which decreases through zero between $.809$ and $.810$. Hence $L_2\le100(.810)^2(1-.809)(4\cdot.810-1.8)<18.1$.

## Uniform bounds during reception

Use $s=1/2-z$ up to $S_f=1/3$ and let $s_e$ denote first possible reception. On $[0,s_e]$ the receiver is free. On $[s_e,S_f]$ put $Y=a^4R$, $\sigma=B+Yz^4$, and

$$
 H=\sqrt{\sigma^2-1-z^2+\mu z^4},\qquad x=\sigma+H,\qquad
 C=\frac1{xH}=\frac{du}{ds},\qquad w=\frac1{2x}.
$$

Use $L=L_e(\mu)$ and write $\mathcal P=\alpha L$, $0\le\alpha\le1$ measurable. Then $\mu'=-\alpha CL$ and $Y'=\alpha CLw$, with primes denoting $s$ derivatives. The initial state is $\mu=8,\ Y=0$. The bound $K_e\le5.5$ keeps $\mu$ positive for finite $u$, and the floor $H\ge1/8$ ensures finite elapsed $u$. The active clock increases strictly, so the control can equivalently be specified along $s$.

As in the [earlier proof](../HDBLAST_STATIC_EMITTER_20261218/optimum.md), $W=x-B$ satisfies

$$
 W'=\frac F{zH},\qquad F=2(17/64-W^2)-z^2,\qquad
 F'+\frac{4W}{zH}F=2z.
$$

The initial value $W(0)=\sqrt{33}/8<.719$ is an upper barrier. Also $F$ can change sign only from negative to positive, so $w$ can rise and then fall at most once. Since $d\mu=-2x\,dY$,

$$
 \mu+2BY\ge\mu+\frac{B}{B+.719}(8-\mu)\ge\frac{8B}{B+.719}.
$$

Completing the square in $z^2$ gives

$$
 H^2\ge\frac{17}{64}-\frac{B+.719}{32B}>.463^2 .
$$

It follows that $1.588<x<1.844$, $.271<w<.317$ and the active retarded time is below $1/[3(1.588)(.463)]<.454$. The total variation of $w$ is below $.092$ and its **positive** variation $\int\max(w',0)\,ds$ is below $.046$.

### Power at the final ray

The initial ceiling can be arbitrarily small near $e_{\rm DEC}$. What matters for the optimization is how far the final ceiling $L_f$ can fall below the largest ceiling $L_{\max}$ along the same trajectory. Uniformly for $e>e_{\rm DEC}$,

$$
 \frac{L_f}{L_{\max}}\ge\min\left(\frac{1.4}{8},\frac{3.15}{18.1}\right)>.174 .
$$

If $\mu_f\ge1.4$, monotonicity of $K_e$ gives $L_f/L(s)\ge\mu_f/\mu(s)\ge1.4/8=.175$. Otherwise use $\mu_f\ge8\exp[-.454(2e+3/e)]$. On $0<\mu\le1.4$, $L_e$ increases with mass. Indeed $t>.92$ and, writing $c=2-1/A^2\le1.8$, the derivative of $t^2(1-t)(4t-c)$ has the sign of $-16t^2+3(4+c)t-2c$. This quadratic decreases with $t$, increases with $c$ and is negative at $(.92,1.8)$.

* For $e\le1.8$, $\mu_f\ge8\exp[-.454(79/15)]>.72$, hence $L_f>L_{1.635}(.72)>3.24$.
* For $e\ge1.8$, $\mu_f\ge8\exp[-.454(5.5)]>.65$, hence $L_f>L_{1.8}(.65)>3.15$.

The auxiliary evaluation at $1.635$ uses only a small mass at which the power formula is positive. It does not assume that radius could support the initial mass 8. The uniform upper bound $18.1$ completes the ratio estimate.

## Why waiting cannot help

For each fixed $e>e_{\rm DEC}$ use $\xi=\int_\mu^8 dm/L_e(m)$. The two state equations are $\xi'=\alpha C$ and $Y'=\alpha CLw$. Introduce the adjoints $\lambda_\xi,\lambda_Y$ for terminal payoff $Y(S_f)$, with terminal data $(0,1)$. Define

$$
 S=\lambda_\xi+Lw\lambda_Y,\qquad j=\alpha CLw z^4/H .
$$

The [first-variation equations](../HDBLAST_STATIC_EMITTER_20261218/optimum.md) apply starting at $s_e$ because the preceding free evolution is fixed at this radius. Explicitly,

$$
 S'=-jS+Lw'\lambda_Y,\qquad
 \lambda_Y'=j\lambda_Y+\alpha z^4 S/H^3,\qquad S(S_f)=L_fw_f .
$$

To see the cancellation, at fixed $s$ the direction $\partial_\xi+Lw\partial_Y$ leaves $x$ unchanged. Thus the explicit $s$ derivative of $w$ agrees with $w'$ along the trajectory. Differentiating the two state equations and integrating against their backward adjoints gives the terminal variation $\delta Y_f=\int_{s_e}^{S_f} CS\,\delta\alpha\,ds$. The coefficients are smooth on the compact range for each fixed admissible $e>e_{\rm DEC}$. Uniform bounds on derivatives of the change of variable at $e_{\rm DEC}$ are unnecessary.

Put $I(s)=\exp\int_{s_e}^s j(v)\,dv$. Since $\int_0^{S_f} z^4ds<1/160$, the estimates above give

$$
 1\le I\le\exp\!\left(\frac{18.1(.317)}{160(1.588)(.463)^2}\right)<1.13,
 \qquad \int_{s_e}^{S_f}\frac{z^4}{H^3}ds<.066 .
$$

Integrate $(IS)'=ILw'\lambda_Y$ and $(\lambda_Y/I)'=\alpha z^4S/(IH^3)$ backward. The total variation estimate yields

$$
 \|S\|_\infty\le1.13(18.1)(.317+.092\|\lambda_Y\|_\infty),
 \qquad \|\lambda_Y\|_\infty\le1+.066\|S\|_\infty .
$$

These inequalities give $\|S\|_\infty<10$, so $\lambda_Y/I\ge1/1.13-.066(10)>0$. If $S$ had a last zero, then on the interval from that zero to $S_f$ one would also have $\lambda_Y\le1$ by the backward integral. On this interval only the positive variation of $w$ can reduce $IS$ below its terminal value. Hence

$$
 I(s)S(s)\ge I(S_f)\big[L_fw_f-.046L_{\max}\big]
 >I(S_f)L_{\max}\big[.174(.271)-.046\big]>0 .
$$

This contradicts a last zero. Interpolating any schedule toward full power by $\alpha_t=\alpha+t(1-\alpha)$ now gives strictly positive derivative of the terminal yield whenever $\alpha<1$ on a set of positive measure. The estimates hold for every interpolant. Thus full saturation is the unique optimum up to null sets on the relevant interval. No condition is placed on later emission.

## Comparing two launch radii

Fix $e_{\rm DEC}<e_1<e_2<2$. The larger emitter has a shorter vacuum delay. It can wait until the first possible reception for $e_1$ and then reproduce the entire smaller-emitter history by choosing $\alpha_2=\alpha_1 L_{e_1}(\mu)/L_{e_2}(\mu)$ at the same $s$. Both receivers then have the same state and the same rate of retarded time along the common part of the history. This schedule is admissible and below full power on a set of positive measure. The strict optimality proof therefore gives a larger maximum at $e_2$.

The saturated equations in $(\mu,Y)$ and the arrival time vary continuously up to the formal endpoint $e=2$. Their limit gives the supremum over distinct radii. It does not construct two separate surfaces at the same initial position. The argument uses a prescribed static layer and its allowed pressure range. Allowing source motion, changing the core, limiting the material response, or specifying a different launch slice can change the comparison.

## Size of the limiting yield

For the formal limit the free-flight delay vanishes. The two-variable [interval calculation](limit.py) gives
$$
 1.7762642675062<\sup_{e<2}Y_f<1.7762642675064 .
$$
Dividing by the [unrestricted total](../HDBLAST_SHELL_TIMING_20261218/timing.md) $4/(9/8+\sqrt{15}/8)$ brackets the ratio between $0.7145568854397$ and $0.7145568854398$. The unrestricted optimum allows a pulse of unbounded peak power at radius 4. Even a vanishing initial gap cannot eliminate the static layer's rate restriction.
