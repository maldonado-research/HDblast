# Replacing the line with a finite set of oscillators

The [conformal line](channel.md) contains arbitrarily high normal frequencies. Can a finite system reproduce the force and energy closely enough for a shell calculation? **Retaining $10^{13}$ oscillators suffices for force error below $7\times10^{-7}$ and density error below $1.2\times10^{-14}$ under the conditions below.** These are conservative analytical bounds. No calculation steps through that many modes. We have no estimate that so many are necessary.

## 1. What is compared

Take either reflecting termination and the prescribed displacement $X(s,0)=\phi(s)$, with the line initially at rest and $\phi(0)=u(0)=0$. Use
$$
 0<z\le2,\qquad 1.5\le D\le10,\qquad
 s=\int_0^t dt'/\alpha,\qquad v=\phi_s=\alpha u .
$$
On a prefix from contact with $t\le9$ assume $.94\le\alpha\le1$, $|H|\le.03$, $|u|\le.2$, $|b_s|\le151$, $|j|\le5$, $|V_\phi|\le17$ and $|f|\le4\times10^{-9}$ in the scalar equation of [the channel model](channel.md). The direct wave force $f$ is distinct from the oscillator force. The [wave estimates](waves.md) must be applied with their own prefix restrictions.

Use the **actual scalar and geometry history in the finite model**. Evaluate the response of the full reflecting line on this same path, writing $h_\infty$ and $E_\infty$ for the retarded force and conformal energy of that line. Thus the estimates give additive errors to use in the evolution equations. They do not compare two separately evolved trajectories at equal time. Such a comparison requires propagation of the errors through the shell dynamics.

Let $\ell=D/2$, $\gamma=1/2$ for a free end and $\gamma=1$ for a fixed end. Number both spectra from $n=0$ here, with
$$
 k_n=2\pi(n+\gamma)/D,\qquad
 b_n=\sqrt{2/\ell}/k_n,\qquad
 \beta_R=(1-R)/(2\ell).
$$
The primary finite prescription retains $n=0,\ldots,N-1$ in the [shifted oscillator action](channel.md#4-the-equivalent-oscillator-tower). Keep the static term in full. With $P_N=\alpha^4h_N$ this gives
$$
 \begin{aligned}
 P_N(s)&=z\beta_R\phi(s)+\frac{4z}{D}\sum_{n<N}\int_0^s\cos[k_n(s-q)]v(q)\,dq,\\
 E_N(s)&=\tfrac12 z\beta_R\phi(s)^2
 +\frac{2z}{D}\sum_{n<N}\left|\int_0^s e^{-ik_n q}v(q)\,dq\right|^2 .
 \end{aligned}
$$
In particular $E_N\ge0$ and $(E_N)_s=P_Nv$. The homogeneous density is $E_N/\alpha^4$ and pressure is one third of that density by the same lapse and scale variation as for the full line. This is a conservative system driven by the past and present scalar. A finite set of resonances has no exact spatial wavefront and can respond differently from a sharply delayed reflection. The cutoff limits the internal frequencies. It does not impose a hard frequency cutoff on the driving signal.

A second prescription retains the static profile $g_R(x)\phi$ and only the first $N$ modes of its homogeneous remainder in the original field action. This adds a boundary kinetic term $z M_N v^2/2$ to both the conformal Lagrangian and energy, with
$$
 M_N=\sum_{n\ge N} b_n^2\le D/(\pi^2N).
$$
Indeed $\sum_{n\ge N}(n+\gamma)^{-2}\le1/N$ by convexity on each unit interval and $\gamma\ge1/2$. The new conformal force is $P_N+z M_N v_s$. The bounds below allow this correction as well.

## 2. Uniform error in the force

Set $S=s(t)<10$. First take any Lipschitz $v$ with $v(0)=0$, and $M=\operatorname{ess\,sup}|v_s|$. The infinite and finite forces in conformal units can be written as convolutions of $v_s$ with
$$
 \begin{aligned}
 J_\infty(q)&=z\left[1+2\sum_{jD<q,\ j\ge1}(-R)^j\right],\\
 J_N(q)&=z\beta_R q+\frac{4z}{D}\sum_{n<N}\frac{\sin(k_n q)}{k_n}
 \qquad(q>0).
 \end{aligned}
$$
The first formula integrates the echo response. The second follows by integration by parts. Write $x=q/D$ and $d=\operatorname{dist}(x,\mathbb Z)$. Away from the integers the difference is
$$
 J_\infty-J_N=\frac{2z}{\pi}\sum_{n\ge N}
 \frac{\sin(2\pi(n+\gamma)x)}{n+\gamma}.
$$
For a fixed end, subtracting $z\beta_R q$ from $J_\infty$ gives the period-one sawtooth $z(1-2x)$ on $0<x<1$. For a free end it gives the square wave of value $z$ there with sign reversed after every unit shift. The sine coefficients of these two waves give the displayed series. Values at their jumps do not affect the integrals.

Two bounds handle the jumps and the rest of each period.

* Since $|\sin(2\pi(n+\gamma)x)|\le 2\pi(n+\gamma)d$ and the full sawtooth or square wave has magnitude at most $z$, the error is at most $z(1+4Nd)$.
* Geometric summation bounds every unweighted partial exponential sum by $1/|\sin(\pi x)|$. Summation by parts and $|\sin(\pi x)|\ge2d$ bound the tail by $z/(\pi Nd)$.

Use the first bound for $d\le1/(4N)$, the second elsewhere. The absolute error repeats after each $D$. Its integral per period is at most $zD[3/4+(2/\pi)\log(2N)]/N$. Since $\lceil S/D\rceil D\le S+D$, convolution and the optional kinetic correction give
$$
 \boxed{\displaystyle |h_N-h_\infty|\le M\,c_N,\qquad
 c_N=\frac z{.94^4 N}
 \left[(S+D)\left(\frac34+\frac2\pi\log(2N)\right)+\frac{D}{\pi^2}\right].}
$$
Here and below $h_N$ can include the optional correction. The bound is almost everywhere when the acceleration has jumps. The last term can be dropped for the primary prescription.

### Closing the estimate on the actual path

There are at most six echoes. The full retarded force evaluated on this path satisfies $|h_\infty|\le2(.2)(1+2\cdot6)/.94^4<7$. The scalar equation gives
$$
 v_s=\alpha^2[2b_s j-(b_s^2+2H)u-V_\phi-f-h_N] .
$$
The terms apart from $h_N$ contribute less than 6088 in magnitude. On the primary trajectory the force error is continuous and starts at zero. Up to any first proposed error of $10^{-6}$ the last equation gives $M<6400$. The estimate above gives $6400 c_N<7\times10^{-7}$ for $N\ge10^{13}$, excluding that first exit. The same argument can be stopped at any wave or geometry limit.

For the second prescription the acceleration equation has positive coefficient $1+z M_N/\alpha^2$ after collecting $v_s$. On any compact regular prefix $M$ is finite because the oscillator variables are continuous and the driving terms are bounded. Hence $M\le6088+7+c_N M$ and again $M<6400$. The estimates use neither a derivative bound on $f$ nor a bound on the number of input knots.

| Minimum $N$ | Upper bound on proper force error |
|---:|---:|
| $10^{13}$ | $7\times10^{-7}$ |
| $10^{14}$ | $7.2\times10^{-8}$ |
| $10^{15}$ | $7.7\times10^{-9}$ |
| $10^{16}$ | $8.2\times10^{-10}$ |
| $10^{17}$ | $8.6\times10^{-11}$ |
| $10^{18}$ | $9.1\times10^{-12}$ |
| $10^{19}$ | $10^{-12}$ |
| $10^{20}$ | $1.1\times10^{-13}$ |
| $10^{21}$ | $1.1\times10^{-14}$ |

## 3. A tighter energy bound

At any conformal time $S$ let $I_n=\int_0^S e^{-ik_n q}v(q)\,dq$ and $B_n=\int_0^S e^{-ik_n q}v_s(q)\,dq$. Integration by parts and $v(0)=0$ give
$$
 k_n^2 |I_n|^2\le 2(|v(S)|^2+|B_n|^2).
$$
Split the history into $m=\lceil S/D\rceil$ blocks of length $D$ and pad the final derivative block with zero. In each block the exponentials divided by $\sqrt D$ are orthonormal. Bessel's inequality in each block and Cauchy–Schwarz across blocks give $\sum_{n\ge N}|B_n|^2\le mD\int_0^S |v_s|^2 dq$. For the primary finite action, the energy difference is exactly the omitted positive tail, so
$$
 0\le E_\infty-E_N
 =\frac{2z}{D}\sum_{n\ge N}|I_n|^2
 \le\frac{zD}{\pi^2N}\left(.2^2+\frac{mD S M^2}{N}\right)
 <\frac{.09}{N}.
$$
The optional boundary energy is nonnegative and less than $.09/N$ as well. The difference of these two nonnegative terms has absolute value below $.09/N$. In either prescription the density error is below $1.2\times10^{-14}$ for $N\ge10^{13}$.

The [rational checker](cutoff.py) tests the numerical margins. The force and energy estimates follow from the oscillator equations and do not establish a physical cutoff in nature, a thermal particle distribution or evidence for an extra spatial dimension.
