# Can smooth switching change the result?

[Study](README.md) · [Calculation](check.py) · [Ramp tests](ramps.py)

At the six tabulated parameter centers, with both donors present in the isolated cell, all twelve signs of the scattering effect on daughter energy and all 24 signs of the mean drive work persist for rise times from 0 through 0.30. A bound below transfers the square-pulse results to this interval. Numerical tests at rise times 1 and 2 give the same signs. The **difference** in work between scattering on and off can change sign.

## Control and energy accounting

Keep the full spin and environment coupling at all times. With $b=\lambda=1$, write the Hamiltonian up to a constant as

$$
H(u)=h_0+g(u)V,\qquad h_0=H_{\rm env}-\delta N_b .
$$

A common envelope multiplies conversion, the inverse process and scattering. During the rise, $g(u)=(1-\cos(\pi u/\tau))/2$ on $[0,\tau]$. A plateau of length $T-\tau$ follows. The fall reverses the rise. This fixes $\int g\,du=T$ and increases elapsed time to $T+\tau$. The comparison controls integrated amplitude. Integrated squared amplitude falls to $T-\tau/4$.

The work done **on** the system satisfies

$$
W=\int g'(u)\langle V\rangle_u\,du=E+A-L,\qquad
E=2\langle N_b\rangle,\quad
L=(2+\delta)\langle N_b\rangle,\quad
A=\langle H_{\rm env}\rangle-E_0.
$$

For the square pulse, use the two jumps of $g$. In the smooth calculation we independently integrate the power at both edges and check the final energy balance. Negative work means that the ideal control receives net energy. The initially excited donors can supply it. This model omits the cost of preparing the donors, generating the waveform and capturing returned energy.

The fixed divisor 4 below is the largest daughter energy. The initial donor energy is $4+2\delta$. All differences are scattering on minus off.

## Why the short ramps preserve the signs

Center the reference square pulse in the same interval by adding free evolution of length $\tau/2$ at each end. This leaves all endpoint means unchanged because the initial mixture commutes with $h_0$ and each endpoint observable commutes with $h_0$. For either profile let $G(u)=\int_0^u g(v)\,dv$. Factoring the propagator as $e^{-iG(u)V}R(u)$ gives generator $e^{iG(u)V}h_0e^{-iG(u)V}$ for $R$. Both profiles have the same final $G$. The difference between the rotated generators is bounded by $\|[h_0,V]\|$ times the absolute difference of the primitives. The unitary Duhamel bound therefore gives

$$
\|U_{\rm smooth}-U_{\rm square}\|
\le \|[h_0,V]\|\int |G_{\rm smooth}-G_{\rm square}|\,du
\le (4+2|\delta|)(1/4-2/\pi^2)\tau^2 =: \epsilon .
$$

On the rise, the primitive difference divided by $\tau$ is $x/2-\sin(\pi x)/(2\pi)-\max(x-1/2,0)$ with $x=u/\tau$. It is nonnegative, vanishes at both ends and has integral $1/8-1/\pi^2$ in $x$. The fall contributes the same absolute integral. Only the spin-dependent link of norm 1 in $H_{\rm env}$ contributes to its commutator with $V$. Each of the two Hermitian conversion terms has norm 1 and commutator norm 1 with $N_b$, since it connects disjoint pairs of states differing by one boson. Scattering commutes with both parts of $h_0$. These estimates hold on the half-line.

An observable of spectral width $w$ changes in mean by at most $w\epsilon$, by subtracting the spectral midpoint and using the triangle inequality. Thus $E/4=N_b/2$ in expectation changes by at most $\epsilon$ per run and the change in the scattering contrast is at most $2\epsilon$. For $\tau\le 0.30$, $1/4-2/\pi^2 < 0.048$ and $2\epsilon\le 0.06048$. The smallest absolute square contrast exceeds 0.068.

For work, put $a=A_{\rm square}/4$ and $h=(\Omega+2+1/\Omega)/4$. The environment energy above ground divided by four has spectrum in $[0,h]$ by the row sum bound and $E_0=-1/\Omega$. In general the change in $W/4$ is at most $(h+|\delta|/2)\epsilon$. For $\Omega=3$ or $\delta=1.5$ this is below 0.100, while all corresponding square work magnitudes divided by four exceed 0.13.

For the remaining cases use the sharper estimate

$$
|W_{\rm smooth}-W_{\rm square}|/4
\le 2\sqrt{a h}\,\epsilon+h\epsilon^2+(|\delta|/2)\epsilon .
$$

Indeed the norms after applying $\sqrt{(H_{\rm env}-E_0)/4}$ to the two final state vectors differ by at most $\sqrt h\,\epsilon$. The same argument works for the mixture by stacking the two vectors weighted by $1/\sqrt 2$. Squaring and bounding the change in $E/4$ gives the result. Here $a<0.017$, $h=81/32$ and $\epsilon\le0.01836$. This gives a drift below 0.0097, while the square work magnitudes divided by four exceed 0.010. These margins apply at the tabulated parameter centers. The argument controls each work sign separately. It allows much smaller differences between the two works to cross zero.

## Numerical checks at longer rise times

The first four result columns give $\Delta E/4$ versus rise time. The last two show individual $W/4$ at $\tau=2$. Use $T=9.7$ for $\delta=0,1/8$ and $T=11.7$ for $\delta=3/2$. A and B have $s=3/4,1/4$ respectively.

| Ω | δ | Case | Square | τ = 0.2 | τ = 1 | τ = 2 | Work off | Work on |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
|3|0|A|+.18795|+.18807|+.18811|+.17996|+.20205|+.31604|
|3|0|B|−.28110|−.28087|−.27331|−.25440|+.27716|+.27943|
|3|1/8|A|+.18501|+.18515|+.18607|+.18131|+.20284|+.29785|
|3|1/8|B|−.38085|−.38081|−.37680|−.36192|+.25665|+.28277|
|3|3/2|A|+.06882|+.06856|+.06418|+.05955|+.27421|+.19873|
|3|3/2|B|+.16734|+.16745|+.16908|+.17369|+.26263|+.12495|
|8|0|A|+.42616|+.42647|+.43109|+.43604|+.00056|+.00057|
|8|0|B|−.34426|−.34436|−.34613|−.34875|+.00022|+.00017|
|8|1/8|A|+.39318|+.39349|+.39884|+.40487|−.02536|−.05058|
|8|1/8|B|−.20223|−.20212|−.20001|−.19562|−.03481|−.02267|
|8|3/2|A|−.09827|−.09827|−.09505|−.07551|−.21776|−.15673|
|8|3/2|B|+.11686|+.11622|+.10196|+.06964|−.08573|−.13739|

At $\Omega=8,\ \delta=0$ in A, the calculated $\Delta W/4$ rises from $-0.00356580$ for the square pulse to $+0.00001228$ at $\tau=2$. The drive still supplies energy with scattering either on or off. Here $\Delta W=\Delta A$ exactly. With $\delta=1/8$ at the same $\Omega$, A and B retain opposite daughter contrasts while all four individual drives receive energy. This distinguishes sensitivity to relative spin orientation from a need for positive net drive work.

### Reproduction

Run the two scripts with Python, NumPy and SciPy.

~~~sh
python3 -I -B check.py
python3 -I -B ramps.py
~~~

The calculation retains five particle configurations, both spin states and bath sites $0,\ldots,n$. It diagonalizes the finite conditional tridiagonal ground problems and propagates both initial preparations independently in the original complex basis. Interchanging the families, rotating the spin with $(U_1+U_2)/\sqrt{2+2s}$ and reversing the sign of bath site 0 maps one preparation to the other while preserving the Hamiltonian and all reported energy observables. The code checks the equality of means without using that reduction.

The square calculation uses sparse matrix exponential action, also checked against dense diagonalization at $n=12$. For smooth edges the solver is DOP853 with absolute tolerance one hundredth of the relative tolerance. The flat portion uses sparse exponential action. Raising $n$ from 64 to 96 and tightening relative tolerance from $2\times10^{-10}$ to $2\times10^{-12}$ changed the smooth means and contrasts per four by less than $8\times10^{-11}$ in this run. Square cutoff drift was below $4\times10^{-13}$. The maximum fine numerical residual across normalization, spin agreement and energy checks was below $5\times10^{-12}$. These convergence checks give numerical evidence for the sampled long ramps. They do not bound all longer profiles, establish equilibration, or test a cosmological origin.
