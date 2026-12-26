# Two disjoint frequency ranges can feed the delayed radiation

[Study](README.md) · [Mechanical budget](budget/budget.md) · [Rational checks](spectral.py) · [Harmonic normalization](../HDBLAST_THERMAL_BANDS_20261226/modes.md)

**A fixed assignment of frequencies supplies each branch with more than 47.4% of the full continuum power per angle. Each requires less than 44.01%.** This is an existence result for mean incident currents. The frequencies assigned to each residence time stay fixed in the emitter frame as the material cools. The angular injection and the fraction of available modes actually admitted can vary with time.

## Which frequencies enter which branch?

Set the reference temperature in anti-de Sitter units to $10^6$. Use natural units. Partition the positive frequency axis at integer multiples of $0.08\,T_{\rm ref}$. Even intervals feed the short residence time $\tau$ and odd intervals feed $2\tau$, counting from zero. There is no conversion between the two classes after injection. In either class a packet at given frequency and direction has a fixed exponential escape law. For a steady, small modulation of the **injected power** with time dependence $e^{i\Omega s}$ the transfer factor is
$$
 H_i(\Omega)=\frac{1}{1+i\Omega\tau_i}.
$$
Its phase lag and its modulus depend on the frequency class. The modulation frequency $\Omega$ is distinct from the packet frequency $\omega$. For example, at $\Omega\tau=1$ the two power modulation amplitudes relative to their inputs are $1/\sqrt2$ and $1/\sqrt5$. This is a test of the postulated local response. A remote spectrum would also depend on redshift, paths, exposure and losses.

At an angle $q=\sin^3\theta$, set $x=\omega/T$, $D=eT$ with emitter radius $e=1.8$, and $h=1/(Dq^{1/3})$. Under the material law $T/T_{\rm ref}=\sqrt{U/0.10278215}$ the budget gives $0.68<T/T_{\rm ref}<1.41$. The offset $q\ge10^{-8}$ gives $h<1/2000$. In $x$ each frequency interval has width $d=0.08\,T_{\rm ref}/T$. Use only whole grid cells $[(n-1)h,nh]$ inside a single such interval and inside $[0.2,16]$. For each $n$ the actual scalar harmonic frequency $x_n=h\sqrt{n^2-1}$ lies inside the cell. The multiplicity is $n^2$ and normal frequencies are continuous. Opening a fraction of the ports means using identical transmission probabilities over the multiplet. At fixed degree the physical frequency determines $q$ uniquely, so disjoint $dq$ elements never claim the same port.

## Uniform capacity proof

With $F_j(x)=x^j/(\exp x-1)$ and $I_j=\int_0^\infty F_j\,dx=j!\,\zeta(j+1)$, measure power per $dq$ in units for which all continuum modes supply $I_4$. From the harmonic count, each retained degree contributes
$$
 h^3 n^2\frac{x_n^2}{\exp(x_n)-1}
 \ \ge\ h[F_4(nh)-h^2F_2(nh)] .
$$
Here $24<I_4<25.125$, $I_2\le3$ and $\max F_4<6$. The last bound follows from monotonicity up to 2 and the maximum of $x^4\exp(-x)$ at 4 on the upper range. The total variation of the unimodal $F_4$ is below 12.

* **Alternation.** The indicator of either set of intervals minus one half has a periodic primitive centered between $-d/4$ and $d/4$. Integration by parts gives an error of at most $3d$ from half the full integral.
* **Tails.** Outside $[0.2,16]$ discard at most $0.2^4/4+2\int_{16}^\infty x^4\exp(-x)\,dx$.
* **Cell edges.** In each period of length $2d$ there is one selected interval. Intersect it with the retained frequency range. At most $2h$ of its length is lost by insisting on whole cells. The sum of period maxima of $F_4$ is at most $I_4/(2d)+12$, by comparing each maximum with its period average plus variation.
* **Discretization.** The remaining right-endpoint error is at most $12h$. The $F_2$ subtraction costs at most $h^2(3+2h)$ by the unimodal sum bound.

These costs sum to less than 0.612 in the stated units. Each disjoint class therefore has more than $(1/2-0.612/24)I_4$. This lower bound covers the entire positive angular support through age 0.8 and both injections with $0<\tau\le0.000162$. No extra uniform loss is assumed.

## Upstream entropy and the unused ports

Take independent thermal inputs, vacuum on the other port and local reabsorption of the unused output. In each class and at each angle, fully pass degrees in ascending order up to the required current, then use at most one partial degree. The local entropy removed at transmission $t$ is bounded below by $S(m)-S((1-t)m)\ge tmx$, where $m=(\exp x-1)^{-1}$ and $S(m)=(1+m)\log(1+m)-m\log m$. This follows from concavity. For a fully open port the excess of temperature times entropy over energy, divided by energy, is
$$
 \frac{-\log(1-\exp(-x))}{xm}\ge \frac{1-\exp(-x)}{x}\ge\frac{1-\exp(-16)}{16}.
$$
When $w\ge1/2$ the integrated demand in either branch exceeds $5.9 f$ in the same units. Indeed $P_i\ge(1-2.56\tau_i)J/2$ and the continuum denominator in the budget decreases when $U<\Sigma$. Thus $\int I_4\eta_i\,dq\ge24(1-2.56\tau_i) f/(4\cdot1.01)$. Each partial degree contributes at most 0.0121 per $dq$ by the earlier harmonic bound. Their combined fraction within one branch is below $0.0121(5/4)/5.9$. Even ignoring the partial degrees' excess, the temperature-weighted local entropy ratio exceeds 1.062 for each branch. The mechanical test needs only 1.04. For smaller $w$ the unity bound suffices.

The returned component of a partially open port remains local in this model. No reflected flux enters the annulus. The packet law has no time-varying carrier frequency, no sideband generation and no net energy cost for switching the ports by assumption. A time-dependent wave scatterer can exchange energy with a drive, store coherence, mix directions, or send radiation back. The assignment above does not realize such a scatterer. It supplies a frequency-dependent intensity model with explicit storage and a testable limit on passive pulse tracking.
