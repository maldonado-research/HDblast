# Why finitely many upper energy bins can miss the sign

[Energy spectrum and inversion](inverse.md) · [Matched timing states](../HDBLAST_TIMING_20261215/README.md) · [Finite source](../HDBLAST_WORK_20261215/clock.md)

**For every fixed finite list of sharp thresholds in the upper strip, there exist two incoming states with identical counts above every threshold and opposite mean energy transfer.** Their full free entrance-time distributions, incoming kinetic mean and variance, and total conversion probabilities also agree. The states may depend on the list. This result applies to the fixed Hamiltonian of the timing study, including its finite coupling.

Let $s=\sigma/d$ label a pair of energy $P+ds$ and $y=K/d$ be the incident kinetic energy of the auxiliary coordinate in units of $d=\Omega-P$. Write $y=r+hx$ with $r=0.42$, $h=0.415$, $-1\le x\le1$, $a=r-h=0.005$, $b=r+h=0.835$. The upper strip of thresholds is

$$
 1+a\le c\le1+b .
$$

The claim covers any finite partition with its internal edges there, including a single bin containing everything below the first cut. It also covers any post-processing of the resulting label. The [continuation argument](continuation.md) and [determinant check](basis.md) extend the claim to all finite sets of sharp cuts, including those below $1+a$. Smeared responses, joint measurements and time distributions through the interaction region require separate analysis.

## 1. Each sharp cut introduces a distinct singularity

For one incident energy write $n(x)=N(y)/\eta$, $t(x)=\Delta(y)/(\eta d)$ as in the timing study. Here $\Delta(y)$ includes the conversion probability. Let $T_c(x)$ denote the probability of conversion with $s>c$, divided by $\eta$. Use the exact kernel $K$ of [the inversion calculation](inverse.md), with its first argument equal to $s-1$. Set $y_c=c-1$. The endpoint at $s=1+y$ gives

$$
 T_c(x)=
 \begin{cases}
 0,& y\le y_c,\\
 \displaystyle\sqrt{y-y_c}\int_0^1
 K(y-(y-y_c)u,y)\,\frac{du}{\sqrt u},&y>y_c .
 \end{cases}
$$

Here $K(y_c,y_c)>0.12$. Thus the right-hand onset is $2K(y_c,y_c)\sqrt{y-y_c}+O((y-y_c)^{3/2})$. The top edge $c=1+b$ gives identically zero and can be discarded. Repeat cuts can also be discarded.

For regularity, $K(\xi,y)$ is continuously differentiable up to the diagonal on $-1\le\xi\le y$, $a\le y\le b$. The two outgoing directions combine into a cosine of $\sqrt{2m(y-\xi)}$ times a bounded spatial separation, a smooth function of $y-\xi$. For the incident wave, eliminate the continuum and use the [Neumann estimate](../HDBLAST_TIMING_20261215/README.md). In the integrated open and closed Green functions substitute respectively $p=\sqrt{2m|1+y-s|}$. The factor $ds$ cancels the inverse outgoing speed. The resulting integrals have smooth integrands proportional to $(1+y+v\mp p^2/(2m))$ times an oscillatory or decaying exponential of $p$ times the spatial separation. Their upper limits are $\sqrt{2m(1+y)}$ and $\sqrt{2m(3-y)}$. Both are smooth here. The parent speed stays positive. Hence the integral operator $B_y$ is continuously differentiable in sup operator norm on the finite interaction region. The uniform contraction bound makes $(I-B_y)^{-1}$ continuously differentiable by the resolvent identity. This proves the stated regularity of the incident wave and kernel. In particular $n,t$ are continuously differentiable through both band endpoints by the same substitution in the full output integrals, with weights $1,s-1$. Each $T_c$ is continuously differentiable away from its onset.

For a function $F$ write $F_o(x)=(F(x)-F(-x))/2$. The odd functions $(T_c)_o$ are linearly independent modulo functions continuously differentiable on the closed band. Indeed, at $x_c=(y_c-r)/h$ the right difference quotient of $(T_c)_o$ diverges as a positive constant times the inverse square root of the step. A cut with onset at $-x_c$ adds a reflected singularity **on the left** at $x_c$, so its right difference quotient is bounded there. Every other distinct cut has bounded right difference quotient there as well. When $x_c=0$ the reflected side of the same cut is zero on the right. For $x_c=-1$ use the one-sided quotient from inside the band. This isolates every coefficient of any putative smooth linear combination.

## 2. A smooth perturbation that leaves all counts unchanged

Use the weighted inner product

$$
 (F,G)=\int_{-1}^1 (1-x^2)^2F(x)G(x)\,dx .
$$

The earlier [interval certificate](../HDBLAST_TIMING_20261215/certificate.py) gives two facts for the exact finite-coupling functions.

* There is an $A>0$ with $(t,1+Ax^2)=0$.
* There is an odd polynomial $H$ with $(x,H)=(n,H)=0$ and $(t,H)>0$. It is the timing study's $h_3-C h_5$ with the exact moment ratio $C$.

The second fact excludes $t_o$ from the span of $x,n_o$. By the distinct singularities just proved, it also excludes $t_o$ from the span of $x,n_o$ and all the $(T_c)_o$. Equality in the weighted space would imply equality everywhere by continuity, since the weight is positive on the interior.

There is consequently an **odd polynomial** $U$ with

$$
 (x,U)=(n,U)=(T_c,U)=0\quad\text{for every listed cut},\qquad (t,U)>0 .
$$

To prove this, map the vector space of all odd polynomials to the finite vector of constraint moments. If $(t,\cdot)$ vanished on its kernel, it would factor through the image and hence be a linear combination of those constraints on all odd polynomials. Uniform polynomial approximation followed by antisymmetrization extends the relation to every continuous odd function. Testing against the continuous odd residual would give the excluded span relation. Reverse the sign of $U$ if necessary. This is an existence argument. It gives no bound on the degree, conditioning or size of the remaining transfer.

## 3. The two physical inputs within the model

Let $Z=(1,1+Ax^2)$ and choose $0<\epsilon<1/(2\|U\|_\infty)$. Use incoming probability densities in $dx$,

$$
 p_\pm(x)=\frac{(1-x^2)^2}{Z}\left(1+Ax^2\pm\epsilon U(x)\right).
$$

These are polynomials on the band, positive throughout its interior, vanishing quadratically at its endpoints. Extending by zero gives continuously differentiable densities. Real nonnegative energy amplitudes $\sqrt{p_\pm((y-r)/h)/h}$ vanish linearly at the endpoints and have square-integrable weak derivatives. The two normalized states have only right-moving incident momenta. Reflection and $(x,U)=0$ give mean $r$ and identical even central moments. Reflection also makes their free entrance amplitudes complex conjugates up to a phase $e^{-2ir\theta}$ in dimensionless time $\theta$, proving equality of the free Kijowski arrival densities at the entrance.

All listed tail counts and the total conversion counts agree exactly by construction. Their conditional versions agree too, since $N>0$ by the positive kernel near the diagonal. Yet the two probability-weighted transfers are

$$
 \frac{\Delta_\pm}{\eta d}=\pm\frac{\epsilon(t,U)}{Z}.
$$

Only the finite-coupling kernel bounds and the two earlier moment facts require quantitative checks. The rest follows analytically. These states differ from a prescribed pair that a suitably selected finite set of bins can distinguish. A complete ideal upper spectrum determines the incident density by Abel inversion. A uniform random threshold over the **whole** output band directly measures the mean through a continuously averaged response. Neither is a finite collection of fixed upper-strip cuts. The sign ambiguity here can become arbitrarily small and implies no macroscopic energy transfer.
