# Opposite corrections with relativistic free energies

[Study guide](README.md) · [Uniform bounds](window.md) · [Arithmetic check](certify.py)

The two ways of sharing daughter modes still give opposite corrections when the energies depend on momentum. Keep the same box, filters and filling as in the [uniform calculation](window.md). Let $Y_{m,B},Y_{m,F}$ denote expected pair counts per mean initial donor with the narrow filter on the boson or fermion respectively. With the masses below, for **every** allowed box and $0<|t|\le 0.02$,

$$
 Y_{m,B}(t)>t^2+0.73\,t^4,\qquad
 Y_{m,F}(t)<t^2-1.39\,t^4.
$$

Every isolated donor has identical conversion probability in the two models at all times. The distinction requires multiple donors. This example changes the free dispersion only. It retains the imposed momentum filters, the conversion Hamiltonian and the absence of independent daughter scattering.

## 1. A mass gap and both signs of detuning

Use $\hbar=c=1$. The nodes are in cycles per unit length, so physical momentum is $2\pi x$ at node $x$. Put
$$
 E_\mu(x)=\sqrt{\mu^2+4\pi^2|x|^2},\qquad
 M=150,\qquad M_a=2M+1/8 .
$$
Both daughters have mass $M$. The donor has mass $M_a$. For $k+p=q$, put $\Delta=E_M(k)+E_M(p)-E_{M_a}(q)$. The triangle inequality applied to $(M,2\pi k)$ and $(M,2\pi p)$ gives $\Delta\ge-1/8$, since increasing mass by $1/8$ raises energy by at most $1/8$.

In either filter assignment, each component of the narrow momentum has magnitude at most $1/4$. For an initially occupied donor the other momentum therefore has components bounded by $3/4$. For a general participating donor use $3/2$ from the wide filter. From $E_M(x)-M\le 4\pi^2|x|^2/(2M)$,
$$
 \Delta\le \frac{12\pi^2}{300}\big[(1/4)^2+R^2\big]-\frac18
 <\begin{cases}
  1/8 & R=3/4,\\
  1 & R=3/2 .
 \end{cases}
$$

The mismatch can have either sign. At zero momenta it is $-1/8$. For $m$ divisible by 16 take each component of $q$ equal to $-1/2$ and of the narrow momentum equal to $3/16$. The other components are $-11/16$. Both filters are positive. Using $E_M(x)+M<301$ here gives $\Delta>12(3.14)^2(9+121)/(256\cdot301)-1/8-30/600>0.024$.

With just one donor the Hamiltonian couples it to the pair states of its own total momentum. Relabeling $k\leftrightarrow p$ carries one such matrix to the other because the energies of the daughters use the same function and the filters are exchanged. The occupation factors on empty daughters are one. This proves the isolated comparison including detuning and inverse conversion.

## 2. Controlling the time-dependent phases

Subtract the conserved operator $M(2N_a+N_b+N_c)$ from the free Hamiltonian, where $N_i$ counts species $i$. The residual dispersions are $e_b=e_c=E_M-M$ and $e_a=E_{M_a}-M_a+1/8$. For each one, on its support, there is a Fourier series with sum of absolute coefficients below one.

To see this, periodically extend $x^2$ from $[-R,R]$, $R=3/2$. Its series is
$$
 R^2\left[\frac13+\frac{4}{\pi^2}\sum_{j\ge1}
 \frac{(-1)^j}{j^2}\cos(\pi jx/R)\right].
$$
The absolute coefficient sum is $R^2$. In three dimensions $4\pi^2|x|^2$ therefore has absolute sum at most $12\pi^2R^2<270$ on the periodic extension. The norm is submultiplicative by convolution. Expanding the square root by the binomial series bounds the norm of $E_\mu-\mu$ by
$$
 \mu\big(1-\sqrt{1-270/\mu^2}\big)
 =\frac{270}{\mu+\sqrt{\mu^2-270}} .
$$
At $\mu=150$ this is below one. At $\mu=M_a$ it stays below one even after adding $1/8$.

For $T=0.02$, multiplying a contraction kernel's momentum symbol by $e^{i(s-u)e_i}$ costs at most $e^T$ in spatial integral norm when $|s-u|\le T$. Indeed each Fourier harmonic translates the original kernel on the spatial torus and the absolute coefficient sum of the phase is at most $e^T$. This works directly on the sampled nodes and does not wrap the momentum addition. The pointwise kernel bounds are unchanged by unit-modulus phases.

The [absolute momentum bounds](window.md) for $2n$ conversion insertions are unchanged since the phases have unit modulus. The tree estimate acquires at most $e^{(2n-1)T}$ from its edges. Consequently the same normalized bound $0.34\,t^4$ applies to the sum for $n\ge3$. In particular, the large-order geometric ratio is bounded by $4000\,e^{2T}T^2/(3/2)^2<3/4$. These are estimates in the interaction picture, so the first two orders still require their own phase checks.

## 3. The margins at two and four insertions

The two-insertion term per mean initial donor is the weighted average of $t^2\operatorname{sinc}^2(\Delta t/2)$, where $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero. The weights sum to one by the donor normalization. Since $1-\operatorname{sinc}^2(x)\le x^2/3$ on this interval, its difference from $t^2$ lies between $-t^4/768$ and zero.

Each four-insertion path has real unphased weight in the occupation basis. Taking the real part replaces its phase by a cosine. Its angle has magnitude at most $4T$, using the detuning bound on **all** participating channels. The absolute path estimate at $n=2$ is $85/3$ after division by $fVt^4$. Hence the shift from the flat four-insertion coefficient has magnitude at most
$$
 (85/3)(4T)^2/2<0.091 .
$$
The flat coefficients are at least $3083123/2592000$ for B and at most $-4811123/2592000$ for F. Subtracting $1/768+0.091+0.34$ from the first and adding $0.091+0.34$ to the second proves the stated bounds. The time interval is sufficient. Nothing here controls the subsequent transfer or establishes a relativistic field theory for the chosen vertex.
