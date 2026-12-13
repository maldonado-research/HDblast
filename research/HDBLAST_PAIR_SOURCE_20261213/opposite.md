# How much can interference change the final number of pairs?

**Two broad, equal and opposite electric pulses give a useful test of counting each crossing as fresh.** For peak strengths between .02 and .046 in the shell units, the exact outgoing Dirac particle number and energy are each within .19% of the corresponding local estimates defined below. This holds at every separation of at least 80 pulse widths. No phase or delay average is assumed. The result concerns a prescribed homogeneous pulse pair in flat spacetime.

## Conditions and result

Use $q=.303$, $s=\Omega_0 t_{\rm phys}$, $\Omega_0^2=q E_0$, mass $\mu=m/\Omega_0\in[.286,.287]$, constant scale factor one and an incoming vacuum. There is no magnetic field. At longitudinal label $k$ and transverse magnitude $\ell$ the two identical spin blocks have Hamiltonian $p(s)\sigma_z+\rho\sigma_x$, where $\rho^2=\mu^2+\ell^2$. Take
$$
 p(s)=k+A\left[\tanh\frac{s+D/2}{T}-\tanh\frac{s-D/2}{T}-1\right],
 \quad A=\beta T,\quad L=AT,\quad a=D/T.
$$
Here $p'$ is the electric field in units of $E_0$, and $\beta$ is the peak strength of either isolated pulse. Take $1000\le T\le10000$, $a\ge80$ and $.01\le\beta\le.1$. Let $F$ be the exact probability of transition between opposite energy levels from the remote past to the remote future. Write $w_\pm=\sqrt{\rho^2+(k\pm A)^2}$. The final frequency is $w_-$.

For one fresh crossing use $f_L=\exp[-\pi\rho^2/(\beta(1-k^2/A^2))]$ on $|k|<A$ and zero outside. Compare with **two isolated local predictions** added at fixed momentum, preserving the initial transverse width and using the final accelerated momentum $k-A$ for both. This specifies the baseline even in the overlap of the pulse tails. For $j=0,1$ define
$$
 \mathcal I_j[g]=\int_{-\infty}^{\infty}dk\int_0^\infty\ell\,d\ell\,(w_-/A)^j g,
 \quad N_j=\mathcal I_j[f_L],\quad R_j=\frac{\mathcal I_j[F]}{2N_j}.
$$
Counting both charges and two spins, the number and energy densities in the scaled units of the [shell model](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) are $q^2\mathcal I_0[F]/\pi^2$ and $q^2 A\mathcal I_1[F]/\pi^2$. Divide the number by two to count each pair once. In the local number integral the change $|dk|=|p'|ds$ on an isolated crossing gives the rate $q^2|p'|^2 e^{-\pi\mu^2/|p'|}/(2\pi^3)$.

The following bounds apply to **both** ratios.

| Peak $\beta$ | Lower | Upper |
|---|---:|---:|
| .01 to .10 | .9606 | 1.0103 |
| .01 to .02 | 1.000001 | 1.0103 |
| .02 to .046 | .9981 | 1.0018 |
| .04 to .046 | .9981 | .9999 |
| .046 to .10 | .9606 | .9995 |
| .045 | .9983 | .9993 |

The discrepancy changes sign. At weak fields the finite duration enhances production. At stronger fields the fermionic occupation from the first passage suppresses the net gain from the second. A single momentum can behave quite differently from the integral.

**Duration alone can reverse the sign.** Fix any $\beta\in[.031,.032]$, any allowed mass and any fixed ratio $D/T\ge80$. For both observables,

| Width $T$ | Lower | Upper |
|---|---:|---:|
| 1000 to 1050 | 1.000008 | 1.00059 |
| 3000 to 10000 | .99983 | .999991 |

Each exact ratio therefore crosses one at least once between $T=1050$ and $T=3000$. The two crossover widths need not coincide. The bounds give no uniqueness.

These are final vacuum scattering results. They give no pointwise production floor, renormalized current during the pulse, guarantee for a self-consistent shell, or bound for closely spaced reversals. The long separation is a hypothesis on these test fields.

## 1. Exact single-passage amplitudes and the coherent product

The [single temporal Sauter spectrum](https://arxiv.org/abs/1405.6182) and its [spinor derivation](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_QUANTUM_PULSE_20261212/bound.md) supply the inputs. Introduce
$$
 x=\frac{w_+-w_-}{2A},\quad d=1-x^2,\quad
 y=T\left(\frac{w_++w_-}{2}-A\right),\quad U=L(1+x),\quad V=L(1-x).
$$
Then $Tw_+=U+y$, $Tw_-=V+y$ and the isolated probability is
$$
 f=e^{-2\pi y} C,\qquad
 C=\prod_{z=U,V}\frac{1-e^{-2\pi z}}{1-e^{-2\pi(z+y)}}.
$$
Strip off free phases relative to each pulse center, using real energy eigenvectors. For an incoming positive energy state write the outgoing amplitudes as $(b_+,b_-)$. The upper spinor component is proportional to the Gauss hypergeometric function with parameters $-iV,1+iU,1-iTw_-$. The [two connection coefficients](https://dlmf.nist.gov/15.10.E21) give, modulo $\pi$,
$$
 \theta=\arg(b_-/b_+)
 =\arg\frac{\Gamma(iTw_+)\Gamma(1-iy)\Gamma(-i(2L+y))}
              {\Gamma(-iTw_+)\Gamma(-iV)\Gamma(1+iU)} .
$$
Real eigenvector normalizations do not affect this expression. The reversed ramp has the transposed scattering matrix since the Hamiltonian is real symmetric and the slices occur in reverse order. Multiplying that transpose by the intervening free phase matrix $\operatorname{diag}(e^{-iDw_+},e^{iDw_+})$ and the original unitary matrix gives the ideal product probability
$$
 F_*=2f(1-f)(1-\cos\phi),\qquad \phi=2(\theta+Dw_+).
$$
Unitarity equates the two opposite transition probabilities. This formula retains [two-passage interference](https://arxiv.org/abs/1109.3489). Section 4 bounds the difference from the true smooth sum of fields.

## 2. Nonoscillatory terms and local comparison

Write $\lambda=2\pi$, $c=\pi\mu^2/\beta$, $h=c/d$, $t=h-c$. In the new variables $k=A(1+y/L)x$, $\rho^2=\beta d(2y+y^2/L)$, so
$$
 \ell\,d\ell\,dk=A\beta(d+2y/L+y^2/L^2)\,dy\,dx,
 \qquad y\ge y_0=\frac{\mu^2/(\beta d)}{1+\sqrt{1+\mu^2/(A^2d)}} .
$$
The identity $h-\lambda y_0=\pi y_0^2/L$ will control finite-width enhancement. In even integrands replace $w_-/A=1+y/L-x$ by $1+y/L$.

In the **local** reference use $x=k/A$ instead, with the same dummy-variable functions $d,h,t$. Put $Z=\int_{-1}^1 d\,e^{-h}dx$. Then
$$
 N_0=\frac{A\beta}{\lambda} Z,\qquad Z\ge .198\,e^{-c/.99},\qquad
 1\le\frac{N_1}{N_0}\le 1+\frac{c+2}{\lambda L}.
$$
The lower estimate on $Z$ uses $|x|\le.1$. The average of $w_\pm/A$ lies between 1 and $1+\rho^2/(2A^2d)$ by the square root tangent estimate. Under the local transverse exponential the mean of $\ell^2$ is $\beta d/\pi$. In $t$ the normalized local angular weight is proportional to $e^{-t}t^{-1/2}(c+t)^{-5/2}$, since $x^2=t/(c+t)$ on the positive half. Its mean $t$ is at most one by decreasing reweighting of the unit exponential. This proves the stated energy comparison.

Let $M_{nj}=\mathcal I_j[f^n]$ for $n=1,2$. For peak and width intervals $[\beta_0,\beta_1]$ and $[T_0,T_1]$ use corresponding extreme values $c_0\le c\le c_1$ and $L_0=T_0^2\beta_0\le L\le L_1=T_1^2\beta_1$. Define
$$
 \delta=10^{-9},\quad Y=c_1/\lambda,\quad
 y_*=\frac{c_0/\lambda}{1+Y/L_0},\quad
 C_0=\pi y_*^2+2(y_*+1/\lambda),\quad
 \Delta_0=\pi Y^2/L_0,\quad B=(c_1+2)/\lambda.
$$
The following estimates use an upper bound $\mathcal U$ constructed below.
$$
 (1-\delta)(1+C_0/L)\le M_{1j}/N_0\le\mathcal U,\qquad
 p_0=\frac{(1-\delta)e^{-c_1}}{2\sqrt2}
 \le M_{2j}/N_0 \le P_0\mathcal U,\quad P_0=\tfrac12e^{-c_0+\Delta_0}.
$$

**Lower estimates.** The minimum $y_0$ occurs at $x=0$ and is at least $y_*$ by the square root tangent. On $t\le24$, $d>.096$, $U,V\ge480$ and $C^n\ge1-4e^{-2\pi\cdot480}$. For $n=2$ keep just $d$ from the radial weight and use $e^{-2\lambda y_0}\ge e^{-2h}$. For $n=1$ retain the lower weight $d(1+2y/L)$. Integrating from $y_0$ gives, apart from the lower bound on $C$, the factor below relative to $d\,e^{-h}/\lambda$.
$$
 e^{h-\lambda y_0}[1+2(y_0+1/\lambda)/L]
 \ge(1+\pi y_*^2/L)[1+2(y_*+1/\lambda)/L]\ge1+C_0/L.
$$
The relative loss in extending the local comparison integral back over $t>24$ is at most $2e^{n(c_1/99-24)}/.198$. Together these losses are below $\delta$. For $n=2$ use
$$
 \frac{\int d\,e^{-2h}dx}{Z}\ge e^{-c}/\sqrt2.
$$
This follows by replacing $t$ by $u/2$ in the numerator and using $(c+u/2)^{-5/2}\ge(c+u)^{-5/2}$.

**Upper estimates.** Replace $C^n$ by one. For $n=1$ integrate the polynomial radial weight against $e^{-\lambda y}$ from $y_0$ upward. Relative to $d\,e^{-h}/\lambda$, at $t\le b$ this is at most
$$
 R(b)=e^{\pi y_b^2/L_0}\left[1+m_1+(1+b/c_0)(2m_1+3m_2+m_3)\right],
 \qquad y_b=(c_1+b)/\lambda.
$$
Here $m_i$ are the moments of $(y_b+X)/L_0$ for $X$ exponential with rate $\lambda$. Use $m_0=1$ and $m_i=(y_b/L_0)^i+i\,m_{i-1}/(\lambda L_0)$. This estimate uses $y_0\le y_b$, $1/d\le1+b/c_0$ and the larger energy weight. The part $t>24$ begins at $\lambda y_0\ge c+24-.021$ by monotonicity and the identity for $h-\lambda y_0$ at $t=24$. Bounding the weight by $(1+y/L)^3$ gives at most $2(1.003)e^{c_1/99-24+.021}/.198<\delta$ relative to $N_0$. A step function majorizing $R(t)$ on each unit interval thus gives
$$
 \mathcal U= R(1)+\sum_{b=1}^{23}[R(b+1)-R(b)]\min(1,2e^{c_1/99-b}/.198)+\delta .
$$
For $n=2$ the same radial integral with exponent doubled is at most $\tfrac12 e^{-\lambda y_0}$ times the $n=1$ integral after dropping $C$, since the polynomial is increasing. This gives the upper bound $P_0\mathcal U$.

## 3. Cancellation at fixed separation

Let $g(z)=\operatorname{Re}\psi(iz)$, with its continuous real extension at zero. By recurrence and the digamma series
$$
 g(z)=-\gamma+\sum_{n\ge1}\frac{z^2}{n(n^2+z^2)}.
$$
For $z\ge0$ each term increases from zero to $1/n$ with derivative at most $1/n^2$. Over any increment of length at most $2L\le 2\cdot10^7$ the change in $g$ is less than 20. Sum the first $2\cdot10^7$ terms using the harmonic bound $1+\log(2\cdot10^7)<18$, then bound the rest by the derivative times the length, giving at most one more.

At fixed $y$ the allowed $x$ form a symmetric interval. Differentiating a continuous branch of the phase gives
$$
 \phi_x=2L[a+2g(U+y)-g(V)-g(U)]\ge2L(a-20).
$$
Indeed the correction in brackets is bounded below by $g(U)-g(V)$. Its total variation is at most $4\cdot20$ by monotonicity of the three terms separately. This controls the phase including the scattering delay.

Put $b(x)=(d+2y/L+y^2/L^2)f(1-f)$ and $W=b(x)(1+y/L-x)^j$. The function $b$ is even and nonincreasing in $|x|$. To see this, $\log[(1-e^{-\lambda z})/(1-e^{-\lambda(z+y)})]$ is concave in $z>0$ by differentiation, so $C$ decreases with $|x|$. Also $f\le e^{-c+\Delta_0}<.08$. Thus $0\le W\le B_y=(2+y/L)(1+y/L)^2e^{-\lambda y}$. Including endpoint jumps to and from zero, the variation of $W$ is at most $2B_y$. The positive variation comes from the initial jump and any increases of $b$, each weighted by at most $2+y/L$ since the other factor is nonnegative and nonincreasing. Integration by parts gives
$$
 \left|\int W e^{i\phi} dx\right|
 \le B_y\left[\frac{1}{L(a-20)}+\frac{40}{L(a-20)^2}\right]\le\frac{B_y}{36L}.
$$
The second term uses the variation of $1/\phi_x$. Integrating from $y_0(0)$ to infinity uses $\lambda y_0(0)\ge c-\Delta_0$ and the moment bound $2+5m_1+4m_2+m_3<2.01$ at $y_b=50/\lambda$, $L_0=10000$. Consequently
$$
 \frac{|\mathcal I_j[f(1-f)\cos\phi]|}{N_0}\le H/L,\qquad
 H=\frac{2.01e^{c_1/99+\Delta_0}}{.198\cdot36}.
$$
This is below $3.7\cdot10^{-5}$ throughout the domain. Combining sections 2 and 3, with $V_*=(1-\delta)C_0-H-B$, gives
$$
 1-\delta-P_0\mathcal U+\min\left(\frac{V_*}{L_0+B},\frac{V_*}{L_1+B}\right)
 \le\frac{\mathcal I_j[F_*]}{2N_j}
 \le\mathcal U-p_0+H/L_0<1.02.
$$
For the lower bound first divide $(1-\delta)(1+C_0/L)-P_0\mathcal U-H/L$ by $1+B/L$, then discard the positive correction $(\delta+P_0\mathcal U)B/(L+B)$.

## 4. Overlapping tails and arbitrarily high momenta

At $s\le0$ replace $p$ by $k+A\tanh((s+D/2)/T)$ and at $s\ge0$ by $k-A\tanh((s-D/2)/T)$. The time integral of the absolute change is $L\log(1+e^{-a})$ on each side. Extending each truncated ramp to its full scattering matrix in place of a constant $k+A$ on the unused side incurs that cost once more per ramp. Duhamel's identity and unitarity therefore bound the change in transition amplitude by $4Le^{-a}$ in common phase conventions. A uniform amplitude error alone cannot be integrated over all momentum.

For $r=\sqrt{k^2+\rho^2}\ge K=4\cdot10^6$, $\omega=\sqrt{\rho^2+p^2}\ge r-A\ge r/1.01$. For either isolated ramp or the actual pair
$$
 \|p'\|_\infty\le.1,\quad \|p'\|_1\le4000,\quad
 \|p''\|_1\le.4,\quad \|p'''\|_1\le.0016 .
$$
These follow from the area and variation of the squared hyperbolic secant and $|(\operatorname{sech}^2)''|\le4\operatorname{sech}^2$. Use instantaneous real eigenvectors with dynamical phases removed. Up to a choice of signs the amplitudes obey
$$
 u'=h_s e^{2i\Phi}v,\qquad v'=-h_s e^{-2i\Phi}u,\qquad
 \Phi'=\omega,\qquad h_s=\rho p'/(2\omega^2)
$$
with $u(-\infty)=0$ and $|u|,|v|\le1$. Put $G=h_s/(2\omega)$. Integrating by parts to an arbitrary time gives
$$
 \|u\|_\infty\le\|G\|_\infty+\int (|G'|+|Gh_s|)\,ds < .13/r^2
$$
by $|G|\le|p'|/(4\omega^2)$, $|G'|\le |p''|/(4\omega^2)+3p'^2/(4\omega^3)$ and $|Gh_s|\le p'^2/(8\omega^3)$. At infinity the endpoint terms vanish. Integrate the oscillatory $G'v$ term by parts once more using $G'/(2\omega)=\rho(p''\omega^{-4}-3p'^2p\omega^{-6})/8$. For the first $Gv'$ term use the preceding uniform bound on $u$. This gives
$$
 |u(+\infty)|\le\int\left[
 \frac{|p'''|}{8\omega^3}+\frac{21|p'p''|}{16\omega^4}
 +\frac{45|p'|^3}{16\omega^5}+\frac{.13}{r^2}\frac{p'^2}{8\omega^3}\right]ds
 <\frac{.0003}{r^3}.
$$
The ideal two-ramp amplitude is bounded by twice this value by unitarity. Since the radial measure is at most $2r^2dr$ and both weights are at most $.101r$ on the tail, the tail contribution to $|\mathcal I_j[F]-\mathcal I_j[F_*]|$ is at most $5(.0003)^2(.101)/K^2$.

Inside $K$ the weighted volume is at most $2K^4$. Thus the weighted $L^2$ norm of the change in amplitudes there is at most $b_*=4\cdot10^7e^{-80}\sqrt2 K^2$. Using $N_j\ge N_0>1.4\cdot10^{-14}$, the ideal product upper bound and Cauchy–Schwarz gives
$$
 \left|R_j-\frac{\mathcal I_j[F_*]}{2N_j}\right|
 \le\frac{2\sqrt{1.02}b_*}{\sqrt{2N_j}}+\frac{b_*^2}{2N_j}
 +\frac{5(.0003)^2(.101)}{K^2\,2N_j}<5\cdot10^{-7}.
$$
Both tables include this allowance.

For fixed $a$ and all other parameters except $T$ fixed, the exact probability at finite momentum is continuous in $T$. Relative to the common incoming and outgoing free Hamiltonian at each width, the time tails have uniformly vanishing integrated norm on the compact width range. Thus finite-interval continuous dependence passes to the scattering limit by Duhamel's identity. The ultraviolet bound above supplies integrable domination for both observables, and the local denominators are continuous and positive. This justifies the intermediate value argument for the sign reversal.


## 5. Reproduction and independent checks

Run these commands in this directory.

```sh
python -I -B opposite.py
python -I -B opposite_check.py
```

[opposite.py](opposite.py) checks the inequalities with exact fractions, $3.14159265<\pi<355/113$ and outward exponential bounds. For $n=2^{36}$ use $e^x\le (1-x/n)^{-n}$ with upward rounding to units of $10^{-55}$ at initialization and every squaring. Reciprocation gives a lower bound on $e^{-x}$. The decimals printed are for inspection. All threshold checks precede or bypass conversion to floating point.

[opposite_check.py](opposite_check.py) uses Python 3.10+, NumPy and SciPy to reproduce [opposite.json](opposite.json) at $\mu=.28611890789888017$. The 15 integrated examples evaluate the center $(M_{1j}-M_{2j})/N_j$, omitting the oscillatory term bounded in section 3 and the tail correction bounded in section 4. The data give two entries for each observable, ordered by number and energy. The local values include the two pulses, both charges and both spins. Changing from 80 to 160 angular Legendre nodes with 24 Laguerre nodes changed the constituent integrals by less than $3.6\cdot10^{-14}$ in relative terms. Independent direct momentum quadrature with 240 Legendre nodes per axis over $|k|\le1.01A$ and $\pi\ell^2/\beta\le80$ differed by less than $8.1\cdot10^{-13}$. These are convergence checks. None enter the rigorous bounds.

At $\beta=.045,T=1000$ the single-pulse number ratio is approximately $1.000119475$. Subtracting the occupation correction $.001255629$ gives a center of $.998863846$. At $\beta=.0319$ the number centers for $T=1000,4000,10000$ are approximately $1.000160333,.999899300,.999884684$. The duration can change which correction dominates.

Four further checks integrate the spinor directly at short widths $T=6,9,12$ outside the theorem, with $D=80T$. DOP853 on $|s|\le D/2+20T$ with relative tolerances $3\cdot10^{-11}$ and $3\cdot10^{-13}$ gives probabilities whose finer values differ from the coherent product by less than $4.4\cdot10^{-12}$ in absolute value. At $\beta=.045,T=6,\ell=.1$, changing $k/A$ from $-.1$ to $.1$ changes the probability relative to $2f(1-f)$ from $.01247$ to $1.99819$. This illustrates why a single mode cannot represent the integrated signal.
