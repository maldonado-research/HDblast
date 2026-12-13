# A mass ramp separates energy convergence from convergence of its derivative

In the [finite momentum model](https://doi.org/10.5281/zenodo.25142899), take $F=0$ and prescribe $m(\eta)=\mu+\xi v\eta$ for $0\le\eta\le T$. Here $\mu>0$, $v\ne0$ and $T>0$. Expand first at $\xi=0$ for every finite cutoff $K$. Let $D_2$ be the coefficient of $\xi^2$ in $D$ and $M_1$ that of $\xi$ in $M$. Since $\alpha=m/\mu$,
$$
 \partial_T D_2(K,T)=(v/\mu) M_1(K,T).
$$
These statements concern the response coefficients of a prescribed history. No uniform expansion in amplitude as $K$ grows is required.

## Exact first variation

With $r=|p|$ each spin block is $r\sigma_z+m\sigma_x$. Put $w=\sqrt{r^2+\mu^2}$ and use real eigenvectors $|+\rangle=(\cos\theta,\sin\theta)$ and $|-\rangle=(-\sin\theta,\cos\theta)$ with $2\theta=\arctan(m/r)$, continued to $r=0$. Use $b=1$ for the initial negative eigenstate and $b=0$ for a prepared state with initial positive amplitude $\xi vr/(4iw^3)$ to first order. The latter is the first-order graph preparation in [the ultraviolet calculation](uv.md).

The moving basis gives the first variation of the positive amplitude in the interaction picture as
$$
 (1-b)\frac{vr}{4iw^3}+\int_0^T\frac{vr}{2w^2}e^{2iw\eta}\,d\eta.
$$
Here the integrand comes from $\partial_\xi\theta'|_{\xi=0}$. Multiplication by the free positive phase gives the terminal coefficient
$$
 a_1=\frac{vr}{4iw^3}(e^{iwT}-b e^{-iwT}).
$$
This retains the initial endpoint. With both spins included the mode energy coefficient is
$$
 4w|a_1|^2=\frac{v^2 r^2}{4w^5}\,[1+b-2b\cos(2wT)] .
$$
The coefficient in $\operatorname{tr}\Gamma_4(C-P_-)$ is $4(r/w)\operatorname{Re}(e^{-iwT}a_1)=bvr^2\sin(2wT)/w^4$.

## Sharp cutoff

Write $W=\sqrt{K^2+\mu^2}$, $x=K/W$, $g(w)=(1-\mu^2/w^2)^{3/2}$ and $B=q^2v^2/(4\pi^2)$. Radial integration gives
$$
 D_2=B\left[\frac{1+b}{2}\mathcal L(K)
      -b\int_\mu^W g(w)\frac{\cos(2Tw)}{w}\,dw\right],
 \quad \mathcal L(K)=\operatorname{asinh}(K/\mu)-x-x^3/3.
$$
Indeed $\mathcal L=\int_0^K r^4\,dr/(r^2+\mu^2)^{5/2}$. It grows as $\log(2K/\mu)-4/3+o(1)$. The oscillatory remainder converges for each fixed $T>0$. Beyond $W\ge2\mu$ its tail is at most $1/(TW)$ by integration by parts since $g(w)/w$ decreases. The initial instantaneous state gives twice the logarithmic coefficient of the prepared state. At $T=0$ the instantaneous energy vanishes identically, so this limit is nonuniform near contact.

Differentiation **before** removing the cutoff gives
$$
 \partial_T D_2=\frac{b B}{T}\left[
 -g(W)\cos(2TW)+\int_\mu^W g'(w)\cos(2Tw)\,dw\right].
$$
The integral converges absolutely. The boundary term persists when $b=1$, even after subtracting the full $\mathcal L$ term in the energy because its coefficient is independent of $T$. Thus for the instantaneous state the subtracted energy coefficient converges at each positive time while the sharp-cutoff mass response has no pointwise limit. The derivative is zero for the prepared state at this order.

For an explicit test, choose successive cutoffs with $W_a=n\pi/T$ and $W_b=(n+1/2)\pi/T$ above the mass. For the instantaneous state the increment of $T\partial_T D_2/B$ lies between $2g(W_a)$ and $2g(W_b)$ by integrating $2Tg(w)\sin(2Tw)$ on this half period. Both bounds tend to two.

Run `python -I -B uvexample.py` with NumPy and SciPy. The [checker](uvexample.py) evolves the spinor and its first variation in a fixed basis and differentiates the endpoint projection separately. It tests both initial states at six momenta, the integrated primitive, the finite-tail bound and the cutoff increments. For $\mu=.28611890789888017$, $v=-.07$ and $T=1.7$, the scaled increments at $n=2,8,32,128$ are approximately $1.98571,1.99894,1.99993,1.999996$. The divergence statement follows analytically. These numerical values only illustrate it.
