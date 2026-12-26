# How much loss can the prescribed band tolerate?

[Study](README.md) · [Rational verifier](loss.py) · [Gradual preparation](launch.md) · [Finite modes](modes.md)

**A 1% uniform reduction in available power already rules out this particular source prescription.** On $0\le s\le0.8$ the largest tolerable fractional loss for the continuum comparison lies between **0.63180% and 0.63183%**. For the [shifted spherical source](shift.md) the power test passes at 0.57% and fails at 0.635%. The continuum numbers are percentages of available power, with a common bracket for the two choices of angular offset.

Use the gradual $K=800$ pair with $\delta=0$ and $0.004$. Multiply the available spectral power at every direction, degree, frequency and age by the same $1-L$. Keep the emitted power, prescribed angular density, width, store and temperature unchanged. This is a test of capacity only, for example when a fraction of otherwise usable ports is unavailable. Dissipation into another reservoir would require a new balance of energy, pressure and entropy. Changing the band, heating the source or changing its power can evade this test.

## Continuum bound

At full launch put $r=V/\Sigma=\alpha d$, where $d$ is the mean cosine deficit and $\alpha=e(g-8\Sigma)/(6b)$. The requested occupancy $\eta$ fits when
$$
 (1-L)^2\,1.01^2(1-r)^5\ \ge\ 1 .
$$
During turn-on, $\eta$ is bounded by its full-launch value at the same $\Sigma$ and band by [monotonicity in the launch fraction](launch.md). With decreasing $\Sigma$, both $\alpha$ and the prescribed width $f$ increase. At fixed $f$ moving the inner edge $q$ outward increases $d$, as does increasing $f$ at fixed $q$. Thus the steered history bounds the unsteered one and a translation by $10^{-8}$ bounds the untranslated band from above.

For $s\le0.635$ use the terminal values of $\alpha,f,q$ through the plateau. From $s=0.697$ to $0.8$ use their values at 0.8. Both segments fit even for $L=0.0063184$. Within the falling edge over $[a,b]$, use $q(a)$ with $\alpha(b),f(b)$ to upper bound the required occupancy. The checker covers this edge with 22 subintervals at $L=0.0063180$. At $s=0.63536$ even the **untranslated** steered band fails for $L=0.0063183$. The strictest demand therefore occurs during the falling edge. The witness time need not be the maximizer.

For the mean deficit the verifier uses $1-\sqrt{1-t}=\sum_{k\ge1} c_k t^k$, $c_1=1/2$, $c_{k+1}/c_k=(2k-1)/(2k+2)$. Average the first eight terms using $z=q+f$ and
$$
 d_8=\sum_{k=1}^8 \frac{3c_k}{(3+2k)f}
      \left[z(z^{2/3})^k-q(q^{2/3})^k\right],
 \qquad 0\le d-d_8\le \frac{(z^{2/3})^9}{1-z^{2/3}}.
$$
For each bound first choose an enclosing width endpoint by monotonicity. Then integrate at that specific width, rounding roots outwards. The declining gate uses $\cos^4(\pi(s-0.635)/0.124)$ with $333/106<\pi<355/113$. Taylor polynomials of degrees 12 and 14 bound the cosine from above and below respectively, clipping to $[0,1]$ for the actual nonnegative cosine. The remaining alternating terms decrease on this range.

## Spherical count

The shifted band retains at least 0.9994 of continuum capacity per angle using [the harmonic bounds](modes.md). Multiplying by $1-0.0057$ still supplies more than $1-0.0063180$ of continuum power. To bound every available degree at the witness, the translated steered band has $W>88000$ from the lower bound on $q$ and $D>10^6$. Use $h=1/88000$. The same upper sum over **all** $n\ge2$ gives power relative to the continuum of at most
$$
 1+\frac{24h+4h(8+6h)+6h^2(3+2h)+5h^3(2+h)}{24}.
$$
Here the leading $I_4$ cancels before bounding the correction. Multiplication by $1-0.00635$ puts even this upper bound below $1-0.0063183$. The monopole lies outside the band. Thus additional frequencies cannot repair this deficit under the stated loss model. The result tests the proposed angular distribution. It gives no universal loss threshold for a higher-dimensional source.

## Independent numerical check

[Direct evaluation](loss_check.py) integrates the cosine analytically in angle. Its primitive is $3(\theta-\sin(4\theta)/4)/8$. A scan of the falling edge followed by local minimization gives approximately 0.63181429% without translation and 0.63181149% with translation, both near $s=0.63536$. Only the rational bounds above cover all times.
