# What does a delayed drag leave in a spectator mode?

[Transfer and checks](spectator.py) · [Directional junction](junction.md) · [Earlier noise convention](https://github.com/maldonado-research/HDblast/blob/23c7ddc689e03138950bdf55bbd9e502b4a18e25/research/HDBLAST_PULSE_SOURCE_20270101/noise/README.md)

**The preparation scale matters more than a short relaxation time in this test.** At fixed $H=.282$, changing the initial momentum from $2H$ to $5H$ roughly triples the retained seed variance. Increasing the response time from zero to $.01$ at $5H$ raises that seed by $0.054\%$ and lowers the coefficient of the thermal variance by $0.154\%$. The background history can still be very sensitive to the response time.

## Preparation after the last ray

Freeze the expansion rate and temperature on a de Sitter patch. Write $u=H(t-t_i)$, $x=p/H=Xe^{-u}$ and $Y=T/H$, with time and energy expressed in consistent units. Normalize the field per logarithmic wavenumber by $H/(2\pi)$. Use $\gamma=10$, $\Gamma=.05$ and define

$$
 q=\Gamma/H,\qquad g=\gamma/H,\qquad
 \alpha=3+q,\qquad d=H\tau .
$$

For a massless spectator $y$ take a dimensionless velocity $z$ and force perturbation $f$. Primes denote derivatives in $u$.

$$
 y'=z,\qquad z'=-x^2 y-\alpha z+f+\sqrt{4qY}\,x^{3/2}\xi(u),
 \qquad d f'=-gz-f,\qquad
 \langle\xi(u)\xi(w)\rangle=\delta(u-w).
$$

Only the independent $\Gamma$ bath supplies classical white noise. The directional channel has quiet input and carries away energy. Assigning it equilibrium noise at temperature $T$ would change this calculation. The factor $x^{3/2}$ implements dilution by the expanding physical volume.

At $u=0$ prepare the free massless de Sitter covariance of $(y,z)$ from the complex mode $(1-iX,-X^2)$, taking the real part of the outer product with its conjugate. Set $f_i=0$ for $d>0$. At $d=0$ eliminate the force using $f=-gz$. The random kicks are independent of the prepared state.

## Late projection

With the noise turned off, look for a conserved linear combination equal to the late field,

$$
 y_\infty=A(x)y+B(x)z+dC(x)f.
$$

Since $x'=-x$, differentiating gives

$$
 xA_x=-x^2B,\qquad xB_x=A-\alpha B-gC,\qquad
 d\,xC_x=B-C .
$$

At $x=0$ the constant displacement mode fixes $A(0)=1$. Regularity gives $B(0)=C(0)=1/(\alpha+g)$. For $d>0$ the other two late exponents solve $d s^2+(1+\alpha d)s+\alpha+g=0$ and have negative real part. At $d=0$ the single velocity exponent is $-(\alpha+g)$. The constant-coefficient evolution is therefore bounded. Its integrable perturbation $x^2=X^2e^{-2u}$ keeps solutions bounded by the variation of constants formula and Grönwall's inequality. The velocity and force decay to zero and the displacement tends to a constant.

Expand each projection coefficient in powers of $x^2$. Denote the terms evaluated at $X$ by $a_j,b_j,c_j$, including $X^{2j}$. Put $D_j=\alpha+2j+g/(1+2jd)$. The full recursion is

$$
 a_0=1,\qquad b_0=c_0=1/D_0,\qquad
 a_j=-\frac{X^2 b_{j-1}}{2j},\qquad
 b_j=\frac{a_j}{D_j},\qquad
 c_j=\frac{b_j}{1+2jd}\quad (j\ge1).
$$

The bound $|b_j/b_{j-1}|\le X^2/(4j^2)$ gives absolute convergence on every finite interval. At $d=0$ this is the Bessel series with order $(\alpha+g)/2$ for instantaneous drag.

Every white impulse in $z$ at $x$ contributes to $y_\infty$ with weight $B(x)$. Adding independent variances gives the output of **transfer(H, tau, X)**,

$$
 \begin{aligned}
 S&=S_{\rm seed}+K_{\rm kick}\,Y,\\
 S_{\rm seed}&=[A(X)-X^2 B(X)]^2+X^2 A(X)^2,\\
 K_{\rm kick}&=4q\int_0^X x^2 B(x)^2\,dx
 =4qX^3\sum_{j,k\ge0}\frac{b_j b_k}{3+2(j+k)} .
 \end{aligned}
$$

A seed above unity can occur even with strong dissipation. The prepared displacement already has variance $1+X^2$. Strong drag arrests much of its subsequent evolution. At $X=5$ and instantaneous response the retained value is about 13 out of 26.

## Opposite signs at fixed expansion rate

For $0<X\le5$, $D_0>37.5$ and $gd=\gamma\tau\le1$, the seed strictly increases with $\tau$ and the kick coefficient strictly decreases. This statement holds with $H$, $\Gamma$ and $\gamma$ fixed and positive. It gives no universal sign for the sum.

To see this, observe that $D_j-D_0=2j[1-gd/(1+2jd)]\ge0$. Both series alternate with decreasing term magnitudes. Thus $0<B(X)\le1/D_0$ and $A(X)-X^2B(X)\ge1-3X^2/(2D_0)>0$. For $j\ge1$ write

$$
 L_j=\partial_d\ln|b_j|=\sum_{k=1}^j
 \frac{2kg}{(1+2kd)[g+(\alpha+2k)(1+2kd)]}.
$$

The next summand is at most $(j+1)/j$ times the last, so $L_{j+1}/L_j\le3$. Termwise differentiation is justified by factorial convergence and $L_j\le j(j+1)$. Consecutive nonzero derivative magnitudes in the $B$ series have ratio at most $3X^2/[2(j+1)D_0]<1$ starting at $j=1$. The first nonzero derivative term is negative. The same bound holds for $A$ starting at $j=2$ since $a_j$ is proportional to $-b_{j-1}$. Its first nonzero derivative term is positive. Hence $B$ decreases and $A$ increases. Applying these signs to the seed and to the integrand for each $0<x\le X$ proves both claims.

## Fixed-rate results and checks

At $H=.282$ the coefficients are

| $\tau$ | Seed at $X=2$ | Kick at $X=2$ | Seed at $X=5$ | Kick at $X=5$ |
|---:|---:|---:|---:|---:|
| 0 | 4.33024679 | .0011945081 | 13.08240880 | .0138424075 |
| .003 | 4.33027545 | .0011944066 | 13.08452066 | .0138359979 |
| .00343 | 4.33027955 | .0011943920 | 13.08482324 | .0138350798 |
| .004 | 4.33028500 | .0011943727 | 13.08522429 | .0138338630 |
| .005 | 4.33029454 | .0011943389 | 13.08592776 | .0138317288 |
| .006 | 4.33030409 | .0011943051 | 13.08663106 | .0138295955 |
| .01 | 4.33034225 | .0011941698 | 13.08944268 | .0138210699 |

Run **python3 -IB spectator.py** with NumPy and SciPy. The transfer function itself uses only the standard library. The independent check advances two covariance matrices by Radau to $u=18$ with relative tolerance $2\times10^{-10}$ and absolute tolerance $2\times10^{-13}$. For the deterministic drift matrix $M$ the covariance equation is $P'=MP+PM^T+Q$. One run propagates the prepared covariance with zero source. The other starts at zero and sets only $Q_{zz}=4qx^3$. The largest relative discrepancy with the series among the 28 coefficients was below $10^{-12}$ on this run.

This comparison assumes a prescribed state at finite momentum. For $X=5$ and $H=.282$ in bulk units, preparation requires $pL=1.41$. The model omits quantum bath fluctuations, potential curvature, fluid and metric perturbations, bulk feedback and variation of the background during transfer. Applying its variance to the rolling field is an additional hypothesis.
