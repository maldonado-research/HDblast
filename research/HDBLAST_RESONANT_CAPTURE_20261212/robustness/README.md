# Does a small change of waveform prevent the climb?

Take the two aligned [reference runs](../live/results.json). Freeze the donor, gap geometry and receiver expansion history separately for each run. Allow the **nonlinear** receiver scalar to respond to a different signed waveform. Conditional on the reference ranges and integral below, it still passes the crest and reaches the end of the shoulder within 0.024 of the last direct ray. This includes the absorbing test field in [bulk.md](../bulk.md), even allowing for a scattered tail.

Write $t$ for receiver proper time since first light, $T$ for the direct pulse duration and $j$ for the reference drive, zero after $T$. Use identical zero initial data and any perturbed drive $J$ satisfying

$$
\frac{\|J-j\|_{L^2(a^3 dt,\,[0,T])}}{\|j\|_{L^2(a^3 dt,\,[0,T])}}
\le 2.5\times10^{-5},\qquad
\int_T^{T+0.03}J^2\,dt \le 10^{-6}.
$$

This tests propagation errors under the chosen boundary law. It leaves open what happens when the changed stress alters the geometry, or a reflected wave reaches the source and changes its emission. It makes no claim about the perturbed evolution after the shoulder.

## Direct illumination

Write $\phi,u$ for the reference displacement and speed, $p,v$ for their changes, $b=b(\phi)$ and $\beta=b(\phi+p)$. With $\dot p=v$ the exact difference equation is

$$
\dot v=-(1+3H+\beta^2)v+2\beta(J-j)
+(\beta-b)[2j-(\beta+b)u]-[V'(\phi+p)-V'(\phi)].
$$

The bracket preserves an important cancellation when $bu$ follows the pulse. Up to any first time $|v|=10^{-4}$, one has $|p|\le 10^{-4}t$. Over the interval $I_t=[\phi-10^{-4}t,\phi+10^{-4}t]$, set

$$
K(t)=54000+L(t)\max_{y\in I_t}|2j-[b(y)+b]u|,\qquad
L(t)\ge\max_{y\in I_t}|b'(y)|.
$$

Here $T<0.0085$, $-10^{-6}<\phi<0.00093$ give $|V''|<54000$ on the entire interval. The maximum over the coupling is taken at its smallest or largest value on $I_t$. For $x=10^6|y|$, the absolute logarithmic derivative of $b$ with respect to $y$ is

$$
10^6\left(\frac{0.2x}{x^2+0.1^2}+\frac{2x}{x^2+69^2}\right).
$$

Maximize the terms separately by clipping $0.1$ and $69$ to the range of $x$, then multiply by the largest coupling to get $L$.

Put $D=1+3H+\beta^2$ and assume $-0.03\le H\le0$. Since $D\ge\beta^2$, the squared norm of the kernel taking $J-j$ to the forcing contribution in $v(t)$ is at most

$$
\int_0^t 4D(s)\exp\left(-2\int_s^t D(z)\,dz\right)ds\le 2.
$$

The other forcing terms together have magnitude at most $K(t)|p(t)|$. For $m(t)=\sup_{s\le t}|v(s)|$, variation of constants and $|p(t)|\le t m(t)$ therefore give

$$
m(t)\le \sqrt2\|J-j\|_{L^2(dt,\,[0,T])}
+\int_0^t s K(s)m(s)\,ds .
$$

Assume $\int_0^T t K(t)\,dt<2.5$, $\int_0^T a^3j^2\,dt<1.351$ and $a>4.69$. Grönwall's inequality yields

$$
m(T)\le e^{2.5}\sqrt{2(1.351)/4.69^3}\,(2.5\times10^{-5})<5\times10^{-5}.
$$

The bound holds up to any proposed first exit and rules it out, so $|p(T)|<4.3\times 10^{-7}$. The [check](check.py) reruns the reference pulses and estimates the integral by trapezoidal quadrature in receiver time.

| Donor grid intervals | center | half_positive |
|---:|---:|---:|
| 256 | 2.185871 | 2.279573 |
| 512 | 2.185337 | 2.279944 |
| 1024 | 2.185380 | 2.279979 |

The continuous reference ranges and integral are hypotheses supported by numerical sampling. These checks do not enclose the numerical solution with rigorous error intervals.

## After the last direct ray

Use $q=\phi+p$, $w=u+v$ and $X=V(q)+w^2/2$. The reference endpoints and the bounds above put $0.000925<q(T)<0.000928$ and $0.060<w(T)<0.061$. Until the first stop, gate $q=0.00123$, or $t=T+0.03$, the entire path has $V(q(T))\le V(q)\le 0.01272$ and $1+2b(q)^2<1.04$. The energy equation gives

$$
-1.04 w^2-J^2\le\dot X=2b(q)wJ-(1+3H+b(q)^2)w^2\le J^2.
$$

Hence $w\le\sqrt{0.061^2+2\times10^{-6}}<0.062$. Integrate the lower bound with $w^2dt=w\,dq$ to obtain

$$
\frac{w^2}{2}\ge V(0.000925)+0.060^2/2-0.01272
-1.04(0.062)(0.00123-0.000925)-10^{-6}>8.14\times10^{-5}.
$$

Thus $w>0.0127$ and even the full allowed distance divided by the unrounded lower speed is below 0.024. This controls the climb after $T$ without assuming monotonicity during the illumination.

## Extending the test-field estimate

For the reference geometry after $T$, continue the inward donor with fixed rest energy $E$ and gap mass $\mu$ as in the [null-clock calculation](../independent/check.py). The reference endpoints give $0.489<E<0.49$, $9.39<\mu<9.40$, $R>4.69$, $dR/ds<-0.48$, $a>4.69$, $-0.014<H<-0.013$ and total reference matter density $e<0.0131$.

Through the next 0.03 the following bounds are self-consistent. While $4.5\le R<a\le4.7$ and $-0.03\le H\le0$, nonnegative radiation $r$ and potential give $\dot e=-H(3u^2+4r)\le0.18 e$, hence $e<0.014$. The reference equation $\dot H=a^{-2}-2\mu/a^4-(1+e)(3u^2+4r)$ implies $-0.15<\dot H<0.05$, keeping $H$ inside its range. Then $4<B_w=a(1+e+H)<5$, so the extra retarded time is at most 0.0075.

For $v_s=dR/ds$ one has $4.81<\beta_s=\mu/(4E)+E/R^2<4.84$. Since $v_s=-\sqrt{\beta_s^2-1-R^2}$, its magnitude grows on descent and stays below 1.5. Thus $3<B_s=\beta_s+v_s-2E/R^2<5$. The gap increases because $dR/dU=B_s v_s<-1.44$ and $da/dU=B_w aH\ge-0.705$. The donor loses at most $7.5(0.0075)$ in radius, closing the range argument.

Apply the [same convolution bound](../bulk.md) from first light with $A_0$ zero after the last direct ray, $U\le0.010$, minimum radius 4.5, maximum gap 0.20 and $4\le B_w\le5$. Still $f<23.1$ and $f_r/2<5$. The relative weighted error is below 0.00296 over this longer interval, so the unweighted integral of $J^2$ **after** $T$ is bounded by the full squared error, below $1.30\times10^{-7}$. The tighter direct bound remains valid independently.

To reproduce [results.json](results.json) from the repository root run

```sh
python research/HDBLAST_RESONANT_CAPTURE_20261212/robustness/check.py --research research --output /tmp/robustness.json
```
